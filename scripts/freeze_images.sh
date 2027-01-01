#!/usr/bin/env bash
#
# scripts/freeze_images.sh
# ---------------------------------------------------------------------------
# Builds a frozen image for every process that declares a `conda` directive,
# and prints the address each one got.
#
# Why this exists. Eight processes have no biocontainer to pin: gprofiler2 is
# not packaged as one, the fgsea image lacks dplyr and tibble, and so on. With
# Wave on and freeze off, those images are built per launch under an address
# that stops being pullable soon after, which is why scripts/build_tre_bundle.sh
# carries a workaround that matches images by tag out of the local Docker store.
# Freezing pushes each build to Seqera's public registry for good, under an
# address that can be named with `container` like any other image.
#
# Run this when a conda spec changes, then paste the addresses it prints into
# the `container` lines of the modules it names. It needs Docker and the
# network. It writes nothing inside the repository.
#
# The specs are read out of the modules rather than written here, so the image
# that gets frozen is built from the same string the module declares. A spec
# edited without rerunning this leaves the module's `container` naming an image
# built from the old spec, which is what the comment in each module warns about.
#
# Usage: scripts/freeze_images.sh [output-dir]
#
set -euo pipefail

REPO=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)
WORKDIR=${1:-$(mktemp -d "${TMPDIR:-/tmp}/rnaseq-flow-freeze.XXXXXX")}
mkdir -p "$WORKDIR"

command -v nextflow >/dev/null || { echo "nextflow not found" >&2; exit 1; }
command -v docker   >/dev/null || { echo "docker not found" >&2; exit 1; }
docker info >/dev/null 2>&1    || { echo "docker is not running" >&2; exit 1; }

# ---- 1. the conda specs, straight from the modules ------------------------
# One record per module: process name, file, spec. A module declares at most
# one conda directive, on a single line, which is how modules/local is written
# and what the grep below assumes.
specs=$(
    for f in "$REPO"/modules/local/*.nf; do
        spec=$(sed -n "s/^[[:space:]]*conda[[:space:]]\+'\([^']*\)'.*$/\1/p" "$f" | head -1)
        [ -n "$spec" ] || continue
        proc=$(sed -n "s/^process[[:space:]]\+\([A-Za-z0-9_]*\).*$/\1/p" "$f" | head -1)
        printf '%s\t%s\t%s\n' "$proc" "${f#"$REPO"/}" "$spec"
    done
)
[ -n "$specs" ] || { echo "no module declares a conda directive" >&2; exit 1; }
# An exit inside the substitution above would only have ended the subshell, so
# the records are checked here instead, where failing stops the script.
while IFS=$'\t' read -r proc file spec; do
    [ -n "$proc" ] && [ -n "$spec" ] || { echo "incomplete record for ${file:-unknown}" >&2; exit 1; }
done <<< "$specs"
echo "== specs found =="
printf '%s\n' "$specs" | cut -f1,2 | sed 's/^/  /'

# ---- 2. a throwaway pipeline that asks Wave for each one ------------------
# Each process does nothing but start, which is enough: the image is built and
# pushed before the task's own command runs. Freeze without a build repository
# of our own puts the image in Seqera's public registry, which needs no account.
{
    printf 'nextflow.enable.dsl = 2\n\n'
    printf '%s\n' "$specs" | while IFS=$'\t' read -r proc file spec; do
        printf "process %s {\n    conda '%s'\n\n    script:\n    \"true\"\n}\n\n" "$proc" "$spec"
    done
    printf 'workflow {\n'
    printf '%s\n' "$specs" | cut -f1 | sed 's/^/    /;s/$/()/'
    printf '}\n'
} > "$WORKDIR/freeze.nf"

cat > "$WORKDIR/freeze.config" <<'CONFIG'
docker.enabled = true
wave {
    enabled = true
    freeze  = true
}
CONFIG

echo "== building =="
nextflow -log "$WORKDIR/nextflow.log" run "$WORKDIR/freeze.nf" \
    -c "$WORKDIR/freeze.config" -w "$WORKDIR/work" -ansi-log false

# ---- 3. the addresses ------------------------------------------------------
# Read back from each task's .command.run, which records the image the task was
# given, rather than from the log, where the address is not printed.
echo
echo "== frozen addresses =="
# Fed from a here-string, not a pipe, so that status survives the loop.
status=0
while IFS=$'\t' read -r proc file spec; do
    run=$(grep -lsE "^### name: '$proc'" "$WORKDIR"/work/*/*/.command.run 2>/dev/null | head -1 || true)
    uri=""
    [ -n "$run" ] && uri=$(sed -n "s/^### container: '\(.*\)'$/\1/p" "$run" | head -1)
    if [ -z "$uri" ]; then
        echo "  $proc: no image recorded, check $WORKDIR/nextflow.log" >&2
        status=1
        continue
    fi
    case "$uri" in
        community.wave.seqera.io/*) ;;
        *) echo "  $proc: $uri is not a frozen address" >&2; status=1; continue ;;
    esac
    printf '  %-16s %s\n    in %s\n' "$proc" "$uri" "$file"
done <<< "$specs"

echo
echo "Paste each address into the container line of the module named under it."
echo "Working directory kept at $WORKDIR"
exit $status
