#!/bin/bash
# Assemble a small update kit for a cluster that already has the package installed (OpenFOAM built):
# new solver source, updated scripts and new prepared cases, no OpenFOAM sources.
#   cluster/make_update.sh <out-dir> <prepared-cases-dir> <version>
# On the cluster: unpack it over the package folder (tar xJf demInterFoam-update-<version>.tar.xz
# --strip-components=1 -C <package folder>), then ./install.sh solver
# config.sh and cases/list.txt are not touched; the new cases come with cases/list_<version>.txt.
set -eo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$1"; CASES="$2"; VER="$3"
[ -n "$OUT" ] && [ -d "$CASES" ] && [ -n "$VER" ] || { echo "usage: $0 <out-dir> <cases-dir> <version>"; exit 1; }
rm -rf "$OUT"; mkdir -p "$OUT/solver" "$OUT/cases"
cp "$REPO"/cluster/{install.sh,run_cases.sh,extract.sh,README.md} "$OUT/"
[ -f "$REPO/cluster/CLAUDE.md" ] && cp "$REPO/cluster/CLAUDE.md" "$OUT/"
cp -r "$REPO/cluster/scripts" "$OUT/"
chmod +x "$OUT"/*.sh "$OUT"/scripts/*.sh
cp -r "$REPO/src" "$REPO/applications" "$OUT/solver/"
find "$OUT/solver" \( -name lnInclude -o -name Make.\* -o -name platforms \) -prune -exec rm -rf {} + 2>/dev/null || true
( cd "$REPO" && git log -1 --format='%H %cd %s' > "$OUT/solver/VERSION" )
cp "$CASES"/list_*.txt "$OUT/cases/"
for d in "$CASES"/*/; do cp -r "$d" "$OUT/cases/"; done
echo "update kit $VER assembled in $OUT"
# ship:  tar cf - -C <parent> <name> | xz -9 -T0 > demInterFoam-update-$VER.tar.xz
