#!/bin/bash
# Assemble the cluster package (run in the development container, not on the cluster).
#   cluster/make_package.sh <out-dir> <sources-dir> [<prepared-cases-dir>]
# <sources-dir> holds OpenFOAM-v2606.tgz, ThirdParty-v2606-slim.tgz (scotch + openmpi sources only)
# and flex-2.6.4.tar.gz. <prepared-cases-dir> holds the ready-to-run cases and list.txt
# (made by cluster/prepare_cases.sh; must include smokeTest).
set -eo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$1"; SRC="$2"; CASES="${3:-}"
[ -n "$OUT" ] && [ -d "$SRC" ] || { echo "usage: $0 <out-dir> <sources-dir> [<cases-dir>]"; exit 1; }
mkdir -p "$OUT/sources" "$OUT/solver" "$OUT/cases"
cp "$REPO"/cluster/{config.sh,install.sh,run_cases.sh,extract.sh,README.md,CLAUDE.md} "$OUT/"
cp -r "$REPO/cluster/scripts" "$OUT/"
chmod +x "$OUT"/*.sh "$OUT"/scripts/*.sh
# OpenFOAM and ThirdParty sources stored as plain tar: the package itself is shipped as .tar.xz, which
# compresses them much better than their own gzip (~75 MB instead of ~100 MB in total)
for f in OpenFOAM-v2606 ThirdParty-v2606-slim; do
    [ -f "$OUT/sources/$f.tar" ] || gunzip -c "$SRC/$f.tgz" > "$OUT/sources/$f.tar"
done
rm -f "$OUT/sources/"*.tgz
[ -f "$OUT/sources/flex-2.6.4.tar.gz" ] || cp "$SRC/flex-2.6.4.tar.gz" "$OUT/sources/"
rm -rf "$OUT/solver"/*
cp -r "$REPO/src" "$REPO/applications" "$OUT/solver/"
find "$OUT/solver" \( -name lnInclude -o -name Make.\* -o -name platforms \) -prune -exec rm -rf {} + 2>/dev/null || true
( cd "$REPO" && git log -1 --format='%H %cd %s' > "$OUT/solver/VERSION" )
if [ -n "$CASES" ]; then
    [ -f "$CASES/list.txt" ] && cp "$CASES/list.txt" "$OUT/cases/"
    for d in "$CASES"/*/; do cp -r "$d" "$OUT/cases/"; done
fi
( cd "$OUT/sources" && sha256sum *.tar *.tar.gz > SHA256SUMS )
echo "package assembled in $OUT"
# ship as one archive:  tar cf - -C <parent> demInterFoam-cluster | xz -9 -T0 > demInterFoam-cluster.tar.xz
