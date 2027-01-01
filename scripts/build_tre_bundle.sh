#!/usr/bin/env bash
#
# Build the offline Singularity bundle for a TRE or air-gapped cluster.
#
#   scripts/build_tre_bundle.sh <version> [work-dir] [destination]
#   scripts/build_tre_bundle.sh 1.8.0
#
# Produces, in the destination directory (default $HOME):
#
#   singularity-<version>/                 the bundle directory
#     *.img                                every container the pipeline uses
#     plugins/nf-prov-<ver>/               the plugin, which Nextflow resolves
#                                          on every run and cannot download here
#     tre.config                           defines -profile tre
#     README.txt
#   rnaseq-flow-<version>-singularity.tar
#   rnaseq-flow-<version>-singularity.tar.sha256
#
# Every image is pulled from its registry, discovered by grepping the
# `container` lines in modules/local/*.nf, so a new module needs nothing here.
# Each lands under the name Nextflow looks for in a Singularity cache directory,
# the URL with / and : turned into -, which is how a run finds it offline.
#
# It was not always one kind. Until 2027-01-01 the eight processes that declare
# a `conda` directive had no registry image at all: Wave built one per launch
# under an address that stopped resolving soon after, so this script had to take
# them from a completed run's task directories and hunt the content down in the
# local Docker store by tag. That meant a run that had exercised all eight,
# --isoform_switch on a Salmon route included. Those eight now name a frozen
# image built from their own spec, so the whole detour is gone along with the
# dependency on Docker. scripts/freeze_images.sh is what mints those addresses.

set -euo pipefail

VERSION="${1:-}"
WORK="${2:-work}"
[ -n "$VERSION" ] || { echo "usage: $0 <version> [work-dir] [destination]" >&2; exit 2; }

REPO="$(cd "$(dirname "$0")/.." && pwd)"
# Third argument, else $HOME. Not $REPO/.. : a repository cloned inside another
# directory of the same name puts the bundle somewhere surprising, and it
# should not land inside the checkout either.
DEST="${3:-$HOME}"
OUT="$DEST/singularity-$VERSION"
TAR="$DEST/rnaseq-flow-$VERSION-singularity.tar"

# The Conda-only processes, and the local image name each gets, discovered the
# same way the registry images already are.
#
# This used to be a hand-maintained list, and it was the one part of the script
# that did not discover itself. A process missing from it is never looked for,
# so the bundle comes out an image short and says nothing about it. The list had
# already fallen behind once: ISOFORM_SWITCH joined on 2026-10-18, when it
# stopped pinning a biocontainer that had no MASS in it, and the comment here
# carried the grep to run by hand instead of running it.
#
# The process name comes from each file's own `process NAME {` line rather than
# from the filename, because quarto.nf declares QUARTO_REPORT. The image name is
# that lowercased with underscores turned into hyphens, which is the convention
# the hand-written list followed.
CONDA_PROCS=$(
    grep -l "^[[:space:]]*conda '" "$REPO"/modules/local/*.nf | while read -r f; do
        proc=$(sed -n 's/^process[[:space:]]\{1,\}\([A-Za-z0-9_]\{1,\}\).*/\1/p' "$f" | head -1)
        if [ -z "$proc" ]; then
            echo "no process declaration found in $f" >&2
            exit 1
        fi
        printf '%s:%s\n' "$proc" "$(printf '%s' "$proc" | tr 'A-Z_' 'a-z-')"
    done | sort
)
[ -n "$CONDA_PROCS" ] || { echo "no module declares a conda directive" >&2; exit 1; }

command -v singularity >/dev/null || { echo "singularity not found" >&2; exit 1; }

mkdir -p "$OUT/plugins"
cd "$REPO"

# ---- 1. the declared containers ------------------------------------------
echo "== registry containers =="
grep -hoE "^\s*container\s+'[^']+'" modules/local/*.nf \
  | sed -E "s/.*'([^']+)'.*/\1/" | sort -u | while read -r uri; do
    img="$OUT/$(echo "$uri" | tr '/:' '--').img"
    if [ -f "$img" ]; then
        echo "  have  $(basename "$img")"
    else
        echo "  pull  $uri"
        singularity build --force "$img" "docker://$uri" >/dev/null 2>&1 \
          || { echo "    FAILED to pull $uri" >&2; exit 1; }
    fi
done

# ---- 2. every conda process must name one ---------------------------------
# The check that used to be a hunt. A process with a `conda` line and no
# `container` has no image in the registry list above, so it would be missing
# from the bundle and nothing would say so until a run failed inside the TRE.
# That happened before: ISOFORM_SWITCH was absent from a hand-written list for
# weeks. The process name comes from each file's own `process NAME {` line, not
# the filename, because quarto.nf declares QUARTO_REPORT.
echo "== conda processes name a frozen image =="
for pair in $CONDA_PROCS; do
    proc="${pair%%:*}"
    file=$(grep -l "^process[[:space:]]\{1,\}$proc[[:space:]{]" "$REPO"/modules/local/*.nf | head -1)
    if ! grep -qE "^[[:space:]]*container[[:space:]]+'[^']+'" "$file"; then
        echo "  $proc declares conda but no container, so its image is not in the" >&2
        echo "  bundle. Run scripts/freeze_images.sh and name the address it gives" >&2
        echo "  in ${file#"$REPO"/}." >&2
        exit 1
    fi
    echo "  ok    $proc"
done

# ---- 3. the plugin --------------------------------------------------------
echo "== plugin =="
PLUGIN_DIR="${NXF_HOME:-$HOME/.nextflow}/plugins"
plugin=$(ls -d "$PLUGIN_DIR"/nf-prov-* 2>/dev/null | sort -V | tail -1 || true)
[ -n "$plugin" ] || { echo "nf-prov not in $PLUGIN_DIR; run the pipeline once" >&2; exit 1; }
cp -r "$plugin" "$OUT/plugins/"
echo "  $(basename "$plugin")"

# ---- 4. tre.config --------------------------------------------------------
# No per-process container overrides any more. Every process names a registry
# image, and each .img in the bundle is named the way Nextflow looks for it in
# NXF_SINGULARITY_CACHEDIR, so a run finds all of them without being told. The
# overrides existed to redirect the eight Conda processes at locally renamed
# copies of their per-launch Wave images.
#
# wave.enabled is already false in nextflow.config. It is repeated here because
# this file travels into the TRE on its own and a bundle that silently depends
# on a setting outside it is the kind of thing that breaks at the worst moment.
{
  echo "profiles {"
  echo "  tre {"
  echo "    wave.enabled = false"
  echo "    singularity.enabled = true"
  echo "    singularity.autoMounts = true"
  echo "  }"
  echo "}"
} > "$OUT/tre.config"

# ---- 5. README ------------------------------------------------------------
# What the bundle was actually built from, recorded inside it.
#
# The images have to match the checkout that uses them, and the filename is a
# label someone chose: it can disagree with the contents, and has. A bundle
# built from a commit ahead of the tag it is named for will not satisfy that
# tag, because the container set moves between releases. ISOFORM_SWITCH is the
# worked example: it pinned a biocontainer up to 1.7.0, took a Wave-built image
# after it, and names a frozen one from 1.11.0, so bundles built on either side
# of those points carry different images for it.
#
# Recording the commit makes that checkable rather than a thing people have to
# be told. `git describe` says whether the build sat on a tag or past one.
GIT_COMMIT=$(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo "unknown")
GIT_DESCRIBE=$(git -C "$REPO" describe --tags --always --dirty 2>/dev/null || echo "unknown")
GIT_BRANCH=$(git -C "$REPO" rev-parse --abbrev-ref HEAD 2>/dev/null || echo "unknown")
MANIFEST_VERSION=$(sed -n "s/^[[:space:]]*version[[:space:]]*=[[:space:]]*'\([^']*\)'.*/\1/p" \
                   "$REPO/nextflow.config" | head -1)
N_CONDA=$(printf '%s\n' $CONDA_PROCS | wc -l)

cat > "$OUT/README.txt" <<EOF
rnaseq-flow offline Singularity image bundle

Built from:
  commit            $GIT_COMMIT
  git describe      $GIT_DESCRIBE
  branch            $GIT_BRANCH
  manifest version  ${MANIFEST_VERSION:-unknown}
  bundle label      $VERSION
  built             $(date -u '+%Y-%m-%d %H:%M UTC')

$(ls "$OUT"/*.img | wc -l) images, for running without internet access (e.g. in a TRE).

CHECK THIS FIRST. These images match the commit above and nothing else. If
"git describe" does not name a plain release tag, this bundle was built from
code ahead of that tag and will not satisfy a checkout of it. Compare against
your checkout with:

  git -C <your-rnaseq-flow> rev-parse --short HEAD

A mismatch shows up as a process failing to find its image, not as a version
error, so it is worth checking rather than discovering.

Usage:
  tar -xf rnaseq-flow-$VERSION-singularity.tar
  export NXF_SINGULARITY_CACHEDIR=\$PWD/singularity-$VERSION
  cp -r \$NXF_SINGULARITY_CACHEDIR/plugins/nf-prov-* ~/.nextflow/plugins/
  export NXF_OFFLINE=true
  nextflow run main.nf -c \$NXF_SINGULARITY_CACHEDIR/tre.config -profile tre,<your-profile> ...

The plugin must go in ~/.nextflow/plugins. Pointing NXF_PLUGINS_DIR at this
bundle does not work: Nextflow reports "No plugins", carries on, and the
RO-Crate is silently missing. NXF_OFFLINE=true is required, not optional.

tre.config turns Wave off and Singularity on. Every image in here is named the
way Nextflow looks for it in NXF_SINGULARITY_CACHEDIR, so nothing points at a
process by name any more. $N_CONDA of them were built from a Conda spec rather
than pulled from a biocontainer; both kinds sit in this directory the same way.

The bundle carries software, not data. Run --download_refs and --download_gmt
outside the TRE and transfer the reference directory in alongside it, keeping
reference_metadata.json with the files. Do not use -profile conda in a TRE: it
resolves environments at run time and needs reachable channels.
EOF

# ---- 6. pack --------------------------------------------------------------
echo "== packing =="
tar -cf "$TAR" -C "$(dirname "$OUT")" "$(basename "$OUT")"
( cd "$(dirname "$TAR")" && sha256sum "$(basename "$TAR")" > "$TAR.sha256" )

echo
echo "bundle:  $OUT  ($(du -sh "$OUT" | cut -f1), $(ls "$OUT"/*.img | wc -l) images)"
echo "tarball: $TAR  ($(du -h "$TAR" | cut -f1))"
echo "sha256:  $TAR.sha256"
