#!/usr/bin/env bash
#
# Check an offline bundle is complete and self-consistent before it is uploaded.
#
#   scripts/verify_tre_bundle.sh <bundle-dir> [tarball]
#   scripts/verify_tre_bundle.sh ~/singularity-1.8.0 ~/rnaseq-flow-1.8.0-singularity.tar
#
# Inside a TRE there is no way to fetch a missing image, so every gap has to be
# found here. Checks that each container the modules declare has an image, that
# no process declaring conda is left without one, that the plugin is present,
# and that the tarball matches its checksum.

set -uo pipefail

BUNDLE="${1:-}"
TARBALL="${2:-}"
[ -d "$BUNDLE" ] || { echo "usage: $0 <bundle-dir> [tarball]" >&2; exit 2; }
REPO="$(cd "$(dirname "$0")/.." && pwd)"

fail=0
note() { printf '  %-7s %s\n' "$1" "$2"; [ "$1" = "MISSING" ] && fail=1; return 0; }

echo "== containers declared in modules/local =="
while read -r uri; do
    img="$BUNDLE/$(echo "$uri" | tr '/:' '--').img"
    [ -f "$img" ] && note ok "$(basename "$img")" || note MISSING "$uri"
done < <(grep -hoE "^[[:space:]]*container[[:space:]]+'[^']+'" "$REPO"/modules/local/*.nf \
         | sed -E "s/.*'([^']+)'.*/\1/" | sort -u)

# A process with a conda line and no container has no image in the list above,
# so the bundle comes out a step short and the TRE is where it is discovered.
# Until 2027-01-01 those images came from a completed run instead and tre.config
# pointed each process at a locally renamed copy, which is what this section
# used to check.
echo "== processes declaring conda name an image =="
for f in "$REPO"/modules/local/*.nf; do
    grep -qE "^[[:space:]]*conda[[:space:]]+'" "$f" || continue
    proc=$(sed -n 's/^process[[:space:]]\{1,\}\([A-Za-z0-9_]\{1,\}\).*/\1/p' "$f" | head -1)
    grep -qE "^[[:space:]]*container[[:space:]]+'[^']+'" "$f" \
        && note ok "$proc" || note MISSING "$proc has conda but no container"
done
[ -f "$BUNDLE/tre.config" ] && note ok tre.config || note MISSING "tre.config"

echo "== supporting files =="
[ -f "$BUNDLE/README.txt" ] && note ok README.txt || note MISSING README.txt
plug=$(ls -d "$BUNDLE"/plugins/nf-prov-* 2>/dev/null | head -1)
[ -n "$plug" ] && note ok "plugins/$(basename "$plug")" || note MISSING "plugins/nf-prov-*"

echo "== counts =="
echo "  images in bundle: $(ls "$BUNDLE"/*.img 2>/dev/null | wc -l)"
echo "  declared in repo: $(grep -hoE "^[[:space:]]*container[[:space:]]+'[^']+'" "$REPO"/modules/local/*.nf | sort -u | wc -l)"
echo "  built from a conda spec: $(grep -lE "^[[:space:]]*conda[[:space:]]+'" "$REPO"/modules/local/*.nf | wc -l)"

if [ -n "$TARBALL" ]; then
    echo "== tarball =="
    if [ -f "$TARBALL" ] && [ -f "$TARBALL.sha256" ]; then
        if ( cd "$(dirname "$TARBALL")" && sha256sum -c "$(basename "$TARBALL").sha256" >/dev/null 2>&1 ); then
            note ok "checksum matches"
        else
            note MISSING "checksum does NOT match"
        fi
    else
        note MISSING "tarball or .sha256 not found"
    fi
fi

echo
[ "$fail" -eq 0 ] && echo "bundle looks complete" || echo "BUNDLE INCOMPLETE, see MISSING above"
exit "$fail"
