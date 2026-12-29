#!/bin/bash
# Make the ready-to-run cases for the cluster package (run in the development container, with
# python3 + numpy and an OpenFOAM v2606 environment that has the demInterFoam solver).
# The cluster then needs no Python: each case ships with its mesh and initial fields.
#   cluster/prepare_cases.sh <out-dir> [smoke|v072|v073]   (v072, v073: only the cases of that update kit)
# Writes <out-dir>/<case>/ for every case below and <out-dir>/list.txt.
set -eo pipefail
REPO="$(cd "$(dirname "$0")/.." && pwd)"
OUT="$1"; ONLY="${2:-}"
[ -n "$OUT" ] || { echo "usage: $0 <out-dir> [smoke]"; exit 1; }
command -v blockMesh >/dev/null || { echo "source an OpenFOAM v2606 environment first"; exit 1; }
mkdir -p "$OUT"; OUT="$(cd "$OUT" && pwd)"
NV="$REPO/cases/nesicVodnik/mknv.py"
EVAP="$REPO/tools/evap"

common_settings() {  # in a case dir: scotch decomposition (core count set at run time), modifiable controlDict
    printf 'FoamFile { version 2.0; format ascii; class dictionary; object decomposeParDict; }\nnumberOfSubdomains 4;\nmethod scotch;\n' \
        > system/decomposeParDict
    foamDictionary -entry runTimeModifiable -set true system/controlDict > /dev/null 2>&1
    # fields written gzip-compressed (smaller on disk and to transfer)
    foamDictionary -entry writeCompression -set on system/controlDict > /dev/null 2>&1
    rm -f Allrun Allpre
}

# ---------------------------------------------------------------------------------------------
# Nesic-Vodnik drop: mknv.py, then the case's own pre-processing (mesh, exact drop volume
# fractions, energy-consistent initial temperature), then the cell centres/volumes in post/.
make_nv() {  # make_nv <name> <mknv args...>
    local name="$1"; shift
    local d="$OUT/$name"
    echo "== $name: mknv.py $*"
    rm -rf "${d:?}"
    python3 "$NV" "$d" "$@" > "$OUT/$name.mk.log"
    ( cd "$d"
      ./Allpre
      postProcess -func writeCellCentres -time 0 > log.C 2>&1
      postProcess -func writeCellVolumes -time 0 > log.V 2>&1
      python3 "$EVAP/ellipsoidAlpha.py" . 0
      python3 "$EVAP/initT.py" .
      mkdir -p post && mv 0/C 0/Cx 0/Cy 0/Cz 0/V post/ 2>/dev/null || true
      common_settings
      # fields every 2 s real time; temperature/solids probes (drop centre and radial points) every 10 steps
      foamDictionary -entry writeInterval -set "$(python3 -c "import json;print(2.0/json.load(open('params.json'))['F'])")" \
          system/controlDict > /dev/null 2>&1
      python3 - <<'PY' >> system/controlDict
import json
P = json.load(open("params.json")); R = P["R"]; h = R/P["cpr"]
cc = lambda x: (int(x//h) + 0.5)*h          # nearest cell centre of the uniform core (not on a face)
e = cc(0.0)
pts = [(e, e, e)] + [(e, cc(f*R), e) for f in (0.25, 0.5, 0.75, 0.9, 0.97)] + [(cc(-0.5*R), e, e), (cc(0.5*R), e, e)]
print("functions\n{\n    dropProbes\n    {\n        type probes; libs (sampling); writeControl timeStep; writeInterval 10;")
print("        fields (T cS sCrust alpha.water Yv);")
print("        probeLocations (" + " ".join("(%.6g %.6g %.6g)" % p for p in pts) + ");\n    }\n}")
PY
      echo "   cells: $(head -20 constant/polyMesh/owner | grep -o 'nCells:[0-9]*')"
    )
    rm -f "$OUT/$name.mk.log"
}

# gel-point lock as in the v0.6.5 runs: close-packing cMax 0.64 to 30 s (real), then cMax 0.42
# (lock at 0.95 x 0.42 = 0.40, the gel point of colloidal silica). Crust physics on from the start.
CRUST="knudsen=1 crustEvap=1 radiation=1"
stage_gel() { echo "0.30 constant/suspensionProperties cMax 0.42" > "$OUT/$1/.stages"; }   # 30 s real / F 100

# ---------------------------------------------------------------------------------------------
# M3 test-2 drying drop: 50 um water drop, 58 x 3 um silica (phi0 0.1) in the octant, 150 C still air,
# explicit DEM, crust module and all M2 particle physics on, REAL surface tension (0.072).
# F = drying acceleration (liquid density / F, viscosity kept). The wet-bulb base case is regenerated
# from the saved test-2 base parameters (cluster/test2_base_params.json) at the requested resolution.
make_t2_base() {  # make_t2_base <cpr>
    local b="$OUT/.t2base_cpr$1"
    [ -d "$b" ] && return 0
    local pj; pj=$(python3 -c "import json,sys; P=json.load(open(sys.argv[1])); P['cpr']=int(sys.argv[2]); print(json.dumps(P))" \
                   "$REPO/cluster/test2_base_params.json" "$1")
    python3 "$EVAP/mkcase.py" "$b.comp" --geom drop3D --json "$pj" > /dev/null
    python3 "$EVAP/to_incompressible.py" "$b.comp" "$b" > /dev/null
    rm -rf "${b:?}.comp"
}
make_t2() {  # make_t2 <name> <cpr> <F> [method: dem|cg2|mppic2|cont] [endTime]
    local name="$1" cpr="$2" F="$3" method="${4:-dem}" end="${5:-}"
    [ -n "$end" ] || end=$(python3 -c "print(0.25/$F)")       # real drying ~0.2 s through the shell stage
    local d="$OUT/$name" pm="$method"
    [ "$method" = cont ] && pm=dem
    make_t2_base "$cpr"
    echo "== $name: test 2 ($method), $cpr cells/R, F $F, sigma 0.072, end $end s"
    rm -rf "${d:?}" "${d:?}.src"
    # same generator and options for every method (as the earlier four-method comparison); the continuum
    # case is derived from the DEM case by mkcont.py (solids as the cS field, continuum crust)
    if [ "$method" = cont ]; then
        python3 "$REPO/cases/dryingDrop/mkcase.py" "$OUT/.t2base_cpr$cpr" "$d.src" dem 0.1 "$F" 1 \
            endTime="$end" sigma=0.072 crust=1 m2=1 > "$OUT/$name.mk.log"
        python3 "$REPO/cases/dryingDrop/mkcont.py" "$d.src" "$d" viscosity=true crust=1 >> "$OUT/$name.mk.log"
        rm -rf "${d:?}.src"
    else
        python3 "$REPO/cases/dryingDrop/mkcase.py" "$OUT/.t2base_cpr$cpr" "$d" "$pm" 0.1 "$F" 1 \
            endTime="$end" sigma=0.072 crust=1 m2=1 > "$OUT/$name.mk.log"
    fi
    ( cd "$d"
      # mirror images of the parcels across the octant's symmetry planes in the contact search (M3 plan)
      if [ "$method" != cont ]; then
          sed -i 's/collisionResolutionSteps 20;/collisionResolutionSteps 20;\n        symmetryImages           true;/' \
              constant/kinematicCloudProperties
          grep -q symmetryImages constant/kinematicCloudProperties || { echo "symmetryImages not set"; exit 1; }
      fi
      ./Allpre
      python3 "$EVAP/initT.py" .
      common_settings
      foamDictionary -entry deltaT -set 1e-8 system/controlDict > /dev/null 2>&1
      foamDictionary -entry writeInterval -set "$(python3 -c "print($end/50)")" system/controlDict > /dev/null 2>&1
      echo "   $(head -20 constant/polyMesh/owner | grep -o 'nCells:[0-9]*'), $(grep -c '^(' constant/kinematicCloudPositions) particles"
    )
    rm -f "$OUT/$name.mk.log"
}

# ---------------------------------------------------------------------------------------------
make_smoke() {
    make_nv smokeTest case=101 F=100 cpr=4 nProcs=2 endReal=0.03 $CRUST
    ( cd "$OUT/smokeTest"
      foamDictionary -entry writeInterval -set 5e-4 system/controlDict > /dev/null 2>&1
      foamDictionary -entry endTime -set 1.5e-3 system/controlDict > /dev/null 2>&1
      echo "5e-4 constant/suspensionProperties cMax 0.42" > .stages )
    make_t2 smokeTestDEM 5 50 dem 2e-5
}
# Nesic-Vodnik drops with capillary suction through the crust, bulk boiling and the water limit
# (solver v0.7.2, on top of the v0.6.5 crust physics), same meshes and staging as nv*_cpr*
SB_LIST='nv101sb_cpr12    16    demInterFoam     200     Nesic-Vodnik 101 C, 12 cells/R, crust physics + capillary suction + boiling + water limit, 0-180 s real
nv178sb_cpr12    16    demInterFoam     105     Nesic-Vodnik 178 C, 12 cells/R, crust physics + capillary suction + boiling + water limit, 0-90 s real
nv101sb_cpr16    32    demInterFoam     730     Nesic-Vodnik 101 C, 16 cells/R, crust physics + capillary suction + boiling + water limit, 0-180 s real
nv178sb_cpr16    32    demInterFoam     375     Nesic-Vodnik 178 C, 16 cells/R, crust physics + capillary suction + boiling + water limit, 0-90 s real'
make_sb() {
    SB="$CRUST suction=1 boiling=1 waterLimit=1"
    make_nv nv101sb_cpr12 case=101 F=100 cpr=12 nProcs=16 endReal=180 $SB; stage_gel nv101sb_cpr12
    make_nv nv178sb_cpr12 case=178 F=100 cpr=12 nProcs=16 endReal=90  $SB; stage_gel nv178sb_cpr12
    make_nv nv101sb_cpr16 case=101 F=100 cpr=16 nProcs=32 endReal=180 $SB; stage_gel nv101sb_cpr16
    make_nv nv178sb_cpr16 case=178 F=100 cpr=16 nProcs=32 endReal=90  $SB; stage_gel nv178sb_cpr16
}
if [ "$ONLY" = v072 ]; then
    make_sb
    { echo "# update kit v0.7.2 (capillary suction + bulk boiling + water limit), solver: ./install.sh solver"
      echo "$SB_LIST"; } > "$OUT/list_v0.7.2.txt"
    exit 0
fi

# Rerun of the two 12 cells/R drops with the corrections found from the December 2026 runs: no drag from solid
# traces in the gas, traces go back into suspension, crust solids keep their volume (docs/clusterRuns/README.md)
if [ "$ONLY" = v073 ]; then
    FIX="$CRUST suction=1 boiling=1 waterLimit=1 crustMinSolids=0.1 resuspendTraces=1 holdCrustVolume=1"
    make_nv nv101fix_cpr12 case=101 F=100 cpr=12 nProcs=16 endReal=150 $FIX; stage_gel nv101fix_cpr12
    make_nv nv178fix_cpr12 case=178 F=100 cpr=12 nProcs=16 endReal=70  $FIX; stage_gel nv178fix_cpr12
    cat > "$OUT/list_v0.7.3.txt" <<'EOF'
# update kit v0.7.3 (corrected Nesic-Vodnik drops), solver: ./install.sh solver
nv101fix_cpr12   16    demInterFoam     170     Nesic-Vodnik 101 C, 12 cells/R, all crust options + trace and crust-volume corrections, 0-150 s real
nv178fix_cpr12   16    demInterFoam      85     Nesic-Vodnik 178 C, 12 cells/R, all crust options + trace and crust-volume corrections, 0-70 s real
EOF
    exit 0
fi

make_smoke
if [ "$ONLY" = smoke ]; then rm -rf "${OUT:?}"/.t2base_cpr*; exit 0; fi

make_sb
make_nv nv101_cpr12 case=101 F=100 cpr=12 nProcs=16 endReal=135 $CRUST; stage_gel nv101_cpr12
make_nv nv178_cpr12 case=178 F=100 cpr=12 nProcs=16 endReal=60  $CRUST; stage_gel nv178_cpr12
make_nv nv101_cpr16 case=101 F=100 cpr=16 nProcs=32 endReal=135 $CRUST; stage_gel nv101_cpr16
make_nv nv178_cpr16 case=178 F=100 cpr=16 nProcs=32 endReal=60  $CRUST; stage_gel nv178_cpr16
for F in 1 5 20 50; do
    make_t2 t2_cpr5_F$F 5 $F
    make_t2 t2_cpr10_F$F 10 $F
done
# four-method comparison (Paper 3 accuracy vs cost): coarse-grained DEM (2x parcels), MP-PIC (2x parcels,
# packing stress) and continuum, next to the DEM runs above, at real sigma: 10 cells/R at F 1 and F 20,
# and 5 cells/R at F 1 for the grid effect
for m in cg2 mppic2 cont; do
    make_t2 t2m_cpr10_F1_$m 10 1 $m
    make_t2 t2m_cpr10_F20_$m 10 20 $m
    make_t2 t2m_cpr5_F1_$m 5 1 $m
done
rm -rf "${OUT:?}"/.t2base_cpr*

{ cat <<'EOF'
# name          cores  solver        CPU-hours  description
# Cores can be changed freely (NPROCS=... ./run_cases.sh submit <case>, or edit this column).
# Run in this order: the four nv*sb cases first (newest physics, solver v0.7.2), then the rest.
EOF
echo "$SB_LIST"
cat <<'EOF'
nv101_cpr12      16    demInterFoam     150     Nesic-Vodnik silica drop, 101 C air, 12 cells/radius, 0-135 s real
nv178_cpr12      16    demInterFoam      70     Nesic-Vodnik silica drop, 178 C air, 12 cells/radius, 0-60 s real
nv101_cpr16      32    demInterFoam     550     Nesic-Vodnik silica drop, 101 C air, 16 cells/radius, 0-135 s real
nv178_cpr16      32    demInterFoam     250     Nesic-Vodnik silica drop, 178 C air, 16 cells/radius, 0-60 s real
t2_cpr5_F1        8    demInterFoam     100     M3 test-2 drying drop (3 um silica, DEM), real sigma, 5 cells/R, no speed-up (F 1)
t2_cpr5_F5        8    demInterFoam      45     same, F 5 (liquid density / 5)
t2_cpr5_F20       8    demInterFoam      20     same, F 20
t2_cpr5_F50       8    demInterFoam      15     same, F 50
t2_cpr10_F1      16    demInterFoam     600     M3 test-2 drying drop, real sigma, 10 cells/R, F 1
t2_cpr10_F5      16    demInterFoam     250     same, F 5
t2_cpr10_F20     16    demInterFoam     100     same, F 20
t2_cpr10_F50     16    demInterFoam      75     same, F 50
t2m_cpr10_F1_cg2     16    demInterFoam  600     4-method comparison: coarse-grained DEM (parcels 2x), 10 cells/R, F 1 (DEM = t2_cpr10_F1)
t2m_cpr10_F1_mppic2  16    demInterFoam  600     4-method comparison: MP-PIC (parcels 2x, packing stress), 10 cells/R, F 1
t2m_cpr10_F1_cont    16    demInterFoam  600     4-method comparison: continuum suspension + crust, 10 cells/R, F 1
t2m_cpr10_F20_cg2    16    demInterFoam  100     same methods at F 20 (DEM = t2_cpr10_F20)
t2m_cpr10_F20_mppic2 16    demInterFoam  100     "
t2m_cpr10_F20_cont   16    demInterFoam  100     "
t2m_cpr5_F1_cg2       8    demInterFoam  100     same methods at 5 cells/R, F 1 (DEM = t2_cpr5_F1)
t2m_cpr5_F1_mppic2    8    demInterFoam  100     "
t2m_cpr5_F1_cont      8    demInterFoam  100     "
EOF
} > "$OUT/list.txt"
echo "cases ready in $OUT"
