#!/bin/bash
# Make the ready-to-run cases for the cluster package (run in the development container, with
# python3 + numpy and an OpenFOAM v2606 environment that has the demInterFoam solver).
# The cluster then needs no Python: each case ships with its mesh and initial fields.
#   cluster/prepare_cases.sh <out-dir> [smoke]
# Writes <out-dir>/<case>/ for every case below and <out-dir>/list.txt.
set -eo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$1"; ONLY="${2:-}"
[ -n "$OUT" ] || { echo "usage: $0 <out-dir> [smoke]"; exit 1; }
command -v blockMesh >/dev/null || { echo "source an OpenFOAM v2606 environment first"; exit 1; }
mkdir -p "$OUT"
NV="$REPO/cases/nesicVodnik/mknv.py"
EVAP="$REPO/tools/evap"

# Nesic-Vodnik drop: mknv.py, then the case's own pre-processing (mesh, exact drop volume
# fractions, energy-consistent initial temperature), then the cell centres/volumes in post/.
make_nv() {  # make_nv <name> <mknv args...>
    local name="$1"; shift
    local d="$OUT/$name"
    echo "== $name: mknv.py $*"
    rm -rf "$d"
    python3 "$NV" "$d" "$@" > "$OUT/$name.mknv.log"
    ( cd "$d"
      ./Allpre
      postProcess -func writeCellCentres -time 0 > log.C 2>&1
      postProcess -func writeCellVolumes -time 0 > log.V 2>&1
      python3 "$EVAP/ellipsoidAlpha.py" . 0
      python3 "$EVAP/initT.py" .
      mkdir -p post && mv 0/C 0/Cx 0/Cy 0/Cz 0/V post/ 2>/dev/null || true
      rm -f Allrun Allpre
      printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod scotch;\n' \
          > system/decomposeParDict
      foamDictionary -entry runTimeModifiable -set true system/controlDict > /dev/null
      echo "$(grep -c . post/V 2>/dev/null) lines in post/V; cells: $(foamDictionary -entry nCells -value constant/polyMesh/owner 2>/dev/null || head -20 constant/polyMesh/owner | grep -o 'nCells:[0-9]*')"
    )
}

# gel-point lock as in the v0.6.5 runs: close-packing cMax 0.64 to 30 s (real), then cMax 0.42
# (lock at 0.95 x 0.42 = 0.40, the gel point of colloidal silica). Crust physics on from the start.
CRUST="knudsen=1 crustEvap=1 radiation=1"
stage_gel() { echo "0.30 constant/suspensionProperties cMax 0.42" > "$OUT/$1/.stages"; }   # 30 s real / F 100

make_smoke() {
    make_nv smokeTest case=101 F=100 cpr=4 nProcs=2 endReal=0.03 $CRUST
    ( cd "$OUT/smokeTest"
      foamDictionary -entry writeInterval -set 1e-4 system/controlDict > /dev/null
      foamDictionary -entry endTime -set 3e-4 system/controlDict > /dev/null
      echo "1e-4 constant/suspensionProperties cMax 0.42" > .stages )
}
make_smoke
[ "$ONLY" = smoke ] && exit 0

make_nv nv101_cpr12 case=101 F=100 cpr=12 nProcs=16 endReal=135 $CRUST; stage_gel nv101_cpr12
make_nv nv178_cpr12 case=178 F=100 cpr=12 nProcs=16 endReal=60  $CRUST; stage_gel nv178_cpr12
make_nv nv101_cpr16 case=101 F=100 cpr=16 nProcs=32 endReal=135 $CRUST; stage_gel nv101_cpr16
make_nv nv178_cpr16 case=178 F=100 cpr=16 nProcs=32 endReal=60  $CRUST; stage_gel nv178_cpr16

cat > "$OUT/list.txt" <<'EOF'
# name          cores  solver        CPU-hours  description
# Cores can be changed freely (NPROCS=... ./run_cases.sh submit, or edit this column).
nv101_cpr12      16    demInterFoam      90     Nesic-Vodnik silica drop, 101 C air, 12 cells/radius, 0-135 s real
nv178_cpr12      16    demInterFoam      45     Nesic-Vodnik silica drop, 178 C air, 12 cells/radius, 0-60 s real
nv101_cpr16      32    demInterFoam     360     Nesic-Vodnik silica drop, 101 C air, 16 cells/radius, 0-135 s real
nv178_cpr16      32    demInterFoam     180     Nesic-Vodnik silica drop, 178 C air, 16 cells/radius, 0-60 s real
EOF
rm -f "$OUT"/*.mknv.log
echo "cases ready in $OUT"
