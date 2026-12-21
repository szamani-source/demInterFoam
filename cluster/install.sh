#!/bin/bash
# demInterFoam cluster package: build OpenFOAM v2606 (from the bundled source) and the solver.
#
#   ./install.sh            build everything (resumes where it stopped if run again)
#   ./install.sh check      only check the prerequisites
#   ./install.sh test       only run the short smoke test of an existing build
#   ./install.sh solver     rebuild only the solver (after unpacking an update kit), then the smoke test
#
# Settings: config.sh (or on the command line, e.g. BUILD_JOBS=32 MPI=openmpi ./install.sh).
# Log: install.log in the package folder. On a cluster, run it on a login node or in an
# interactive job (it takes 1-3 hours, mostly OpenFOAM; ~1 h with 16 cores).
set -eo pipefail
PKG_DIR="$(cd "$(dirname "$0")" && pwd)"
export PKG_DIR
. "$PKG_DIR/config.sh"
STEP="${1:-all}"
LOG="$PKG_DIR/install.log"
[ "$STEP" = all ] && exec > >(tee -a "$LOG") 2>&1

say()  { echo "== $(date '+%F %T') $*"; }
die()  { echo "ERROR: $*" >&2; exit 1; }

if [ -n "$MODULES" ]; then
    command -v module >/dev/null 2>&1 || die "MODULES is set but the 'module' command is not available"
    for m in $MODULES; do module load "$m" || die "module load $m failed"; done
fi
mkdir -p "$PREFIX/tools/bin"
export PATH="$PREFIX/tools/bin:$PATH"

# ---------------------------------------------------------------- 1. checks
detect_mpi() {
    if [ "$MPI" != auto ]; then echo "$MPI"; return; fi
    command -v mpicc >/dev/null 2>&1 || { echo none; return; }
    if mpicc --showme:version >/dev/null 2>&1; then echo openmpi
    elif mpicc -v 2>&1 | grep -qi "intel"; then echo intelmpi
    elif mpicc -show >/dev/null 2>&1; then echo mpich
    else echo none; fi
}

check() {
    say "checking prerequisites"
    local bad=0
    for t in gcc g++ make tar gzip awk sed; do
        command -v $t >/dev/null 2>&1 || { echo "  missing: $t"; bad=1; }
    done
    if [ "$COMPILER" = Gcc ]; then
        local v; v=$(g++ -dumpversion | cut -d. -f1)
        echo "  g++ $(g++ -dumpfullversion 2>/dev/null || g++ -dumpversion)"
        [ "${v:-0}" -ge 8 ] || { echo "  g++ $v is too old: OpenFOAM v2606 needs g++ 8 or newer (C++17). Load a newer gcc module."; bad=1; }
    fi
    printf '#include <zlib.h>\nint main(){return 0;}\n' > /tmp/zt_$$.c
    if gcc /tmp/zt_$$.c -o /tmp/zt_$$ -lz >/dev/null 2>&1; then echo "  zlib: ok"
    else echo "  missing: zlib development files (zlib.h, libz). Load a zlib module or ask for zlib-devel."; bad=1; fi
    rm -f /tmp/zt_$$*
    if command -v flex >/dev/null 2>&1; then echo "  flex: $(flex --version)"
    else
        echo "  flex: not found, the bundled flex 2.6.4 will be built"
        command -v m4 >/dev/null 2>&1 || { echo "  missing: m4 (needed to build and run flex)"; bad=1; }
    fi
    local mpi; mpi=$(detect_mpi)
    case "$mpi" in
        openmpi|intelmpi|mpich) echo "  MPI: $mpi ($(command -v mpicc))";;
        bundled) echo "  MPI: bundled Open MPI 4.1.2 will be built";;
        *) echo "  MPI: no mpicc found. Load your MPI module, or set MPI=bundled in config.sh."; bad=1;;
    esac
    local free; free=$(df -Pk "$PREFIX" | awk 'NR==2{print int($4/1048576)}')
    echo "  free space at $PREFIX: ${free} GB (need ~5)"
    [ "${free:-0}" -ge 5 ] || echo "  WARNING: may be too little space"
    [ $bad = 0 ] || die "prerequisites missing (see above)"
    echo "MPI_KIND=$mpi" > "$PKG_DIR/config.local.sh"
    say "prerequisites ok"
}

# ---------------------------------------------------------------- 2. flex
build_flex() {
    command -v flex >/dev/null 2>&1 && return 0
    say "building flex 2.6.4"
    local b="$PREFIX/build-flex"; rm -rf "$b"; mkdir -p "$b"
    tar xzf "$PKG_DIR/sources/flex-2.6.4.tar.gz" -C "$b"
    ( cd "$b/flex-2.6.4" && ./configure --prefix="$PREFIX/tools" --disable-nls \
        && make -j"$BUILD_JOBS" && make install ) > "$PREFIX/log.flex" 2>&1 || die "flex build failed, see $PREFIX/log.flex"
    rm -rf "$b"
}

# ---------------------------------------------------------------- 3. OpenFOAM
unpack_of() {
    if [ ! -f "$PREFIX/OpenFOAM-v2606/etc/bashrc" ]; then
        say "unpacking OpenFOAM v2606 source"
        tar xf "$PKG_DIR/sources/OpenFOAM-v2606.tar" -C "$PREFIX"
    fi
    if [ ! -d "$PREFIX/ThirdParty-v2606" ]; then
        say "unpacking ThirdParty (scotch, Open MPI sources)"
        tar xf "$PKG_DIR/sources/ThirdParty-v2606-slim.tar" -C "$PREFIX"
    fi
    # MPI choice -> etc/prefs.sh (read by OpenFOAM's etc/bashrc)
    . "$PKG_DIR/config.local.sh"
    local P="$PREFIX/OpenFOAM-v2606/etc/prefs.sh"
    {
        echo "# written by demInterFoam install.sh"
        case "$MPI_KIND" in
            openmpi)  echo "export WM_MPLIB=SYSTEMOPENMPI";;
            intelmpi) echo "export WM_MPLIB=INTELMPI";;
            bundled)  echo "export WM_MPLIB=OPENMPI"; echo "export FOAM_MPI=openmpi-4.1.2";;
            mpich)
                local show inc libs root
                show=$(mpicc -show)
                inc=$(echo "$show" | tr ' ' '\n' | grep '^-I' | tr '\n' ' ')
                libs=$(echo "$show" | tr ' ' '\n' | grep -E '^-L|^-l|^-Wl' | tr '\n' ' ')
                root=$(cd "$(dirname "$(command -v mpicc)")/.." && pwd)
                echo "export WM_MPLIB=SYSTEMMPI"
                echo "export MPI_ROOT=\"$root\""
                echo "export MPI_ARCH_FLAGS=\"-DMPICH_SKIP_MPICXX -DOMPI_SKIP_MPICXX\""
                echo "export MPI_ARCH_INC=\"$inc\""
                echo "export MPI_ARCH_LIBS=\"$libs\"";;
        esac
    } > "$P"
}

of_env() {
    set +eu
    . "$PREFIX/OpenFOAM-v2606/etc/bashrc" WM_COMPILER="$COMPILER" > /dev/null 2>&1
    set -e
    [ -n "$WM_PROJECT_DIR" ] || die "sourcing OpenFOAM's etc/bashrc failed"
    [ -d "$PREFIX/tools/include" ] && export CPATH="$PREFIX/tools/include${CPATH:+:$CPATH}"
    export WM_NCOMPPROCS="$BUILD_JOBS"
    if [ "$(id -u)" = 0 ]; then export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1; fi
}

build_thirdparty() {
    [ -f "$PREFIX/.done_thirdparty" ] && return 0
    of_env
    cd "$WM_THIRD_PARTY_DIR"
    if [ "$WM_MPLIB" = OPENMPI ]; then
        say "building bundled Open MPI 4.1.2 (~15 min)"
        ./makeOPENMPI > "$PREFIX/log.openmpi" 2>&1 || die "Open MPI build failed, see $PREFIX/log.openmpi"
        of_env
    fi
    say "building scotch / ptscotch"
    ./makeSCOTCH > "$PREFIX/log.scotch" 2>&1 || die "scotch build failed, see $PREFIX/log.scotch"
    of_env
    touch "$PREFIX/.done_thirdparty"
}

build_openfoam() {
    of_env
    cd "$WM_PROJECT_DIR"
    if [ -f "$PREFIX/.done_openfoam" ]; then say "OpenFOAM already built (delete $PREFIX/.done_openfoam to rebuild)"; return 0; fi
    say "OpenFOAM: wmake tools"
    ./wmake/src/Allmake > "$PREFIX/log.wmake" 2>&1 || die "wmake tools failed, see $PREFIX/log.wmake"
    if [ "$OF_BUILD" = full ]; then
        say "OpenFOAM: full build with $BUILD_JOBS jobs (log: $PREFIX/log.openfoam)"
        ./Allwmake -j "$BUILD_JOBS" -s -q > "$PREFIX/log.openfoam" 2>&1 || true
    else
        say "OpenFOAM: libraries with $BUILD_JOBS jobs (log: $PREFIX/log.openfoam; the longest step)"
        src/Allwmake -j "$BUILD_JOBS" -s -q > "$PREFIX/log.openfoam" 2>&1 || true
        say "OpenFOAM: utilities and two-phase libraries"
        local A=applications/utilities U
        for U in mesh/generation/blockMesh parallelProcessing/decomposePar parallelProcessing/reconstructPar \
                 parallelProcessing/redistributePar preProcessing/setFields preProcessing/setAlphaField \
                 preProcessing/setExprFields preProcessing/mapFields mesh/manipulation/topoSet \
                 mesh/manipulation/checkMesh mesh/manipulation/createPatch miscellaneous/foamDictionary \
                 miscellaneous/foamListTimes miscellaneous/foamFormatConvert postProcessing/postProcess; do
            if [ -x "$A/$U/Allwmake" ]; then "$A/$U/Allwmake" -s >> "$PREFIX/log.openfoam" 2>&1 || true
            else wmake -s "$A/$U" >> "$PREFIX/log.openfoam" 2>&1 || true; fi
        done
        local C=applications/solvers/multiphase/compressibleInterFoam
        for L in twoPhaseMixtureThermo surfaceTensionModels VoFphaseCompressibleTurbulenceModels; do
            wmake -s libso "$C/$L" >> "$PREFIX/log.openfoam" 2>&1 || true
        done
    fi
    # verify what the solver and the cases need
    local miss=""
    for e in blockMesh decomposePar reconstructPar setFields setAlphaField foamDictionary postProcess foamListTimes; do
        [ -x "$FOAM_APPBIN/$e" ] || miss="$miss $e"
    done
    for l in libfiniteVolume libinterfaceProperties libgeometricVoF liblagrangianIntermediate libsurfaceFilmModels \
             libscotchDecomp libptscotchDecomp libtwoPhaseMixtureThermo libVoFphaseCompressibleTurbulenceModels \
             libincompressibleInterPhaseTransportModels libVoFphaseTurbulentTransportModels; do
        [ -f "$FOAM_LIBBIN/$l.so" ] || [ -f "$FOAM_LIBBIN/${FOAM_MPI:-x}/$l.so" ] || miss="$miss $l"
    done
    [ -z "$miss" ] || die "OpenFOAM build incomplete, missing:$miss. See the errors near the end of $PREFIX/log.openfoam"
    touch "$PREFIX/.done_openfoam"
    say "OpenFOAM build complete"
}

# ---------------------------------------------------------------- 4. solver
build_solver() {
    of_env
    export FOAM_USER_APPBIN="$PREFIX/demInterFoam/bin" FOAM_USER_LIBBIN="$PREFIX/demInterFoam/lib"
    mkdir -p "$FOAM_USER_APPBIN" "$FOAM_USER_LIBBIN"
    local S="$PREFIX/demInterFoam/source"
    say "solver: copying source"
    rm -rf "$S"; mkdir -p "$S"; cp -r "$PKG_DIR/solver/src" "$PKG_DIR/solver/applications" "$S/"
    cd "$S"
    say "solver: libdemModules"
    wmake -j "$BUILD_JOBS" libso src/demModules > "$PREFIX/log.solver" 2>&1 || die "libdemModules failed, see $PREFIX/log.solver"
    for a in demInterFoam compressibleDemInterFoam; do
        say "solver: $a"
        wmake -j "$BUILD_JOBS" "applications/$a" >> "$PREFIX/log.solver" 2>&1 || die "$a failed, see $PREFIX/log.solver"
    done
    [ -x "$FOAM_USER_APPBIN/demInterFoam" ] && [ -x "$FOAM_USER_APPBIN/compressibleDemInterFoam" ] \
        || die "solver binaries missing, see $PREFIX/log.solver"
    say "solver build complete"
}

# ---------------------------------------------------------------- 5. smoke test
smoke_test() {
    . "$PKG_DIR/scripts/env.sh"
    local c T n
    for c in smokeTest smokeTestDEM; do
        say "smoke test $c: short 2-core run"
        T="$PREFIX/$c"; rm -rf "${T:?}"; cp -r "$PKG_DIR/cases/$c" "$T"
        echo 2 > "$T/.ncores"; echo demInterFoam > "$T/.solver"
        "$PKG_DIR/scripts/runcase.sh" "$T" > "$T/run.out" 2>&1 || { tail -30 "$T/run.out"; die "smoke test failed, see $T/run.out and $T/log.demInterFoam.*"; }
        [ -f "$T/DONE" ] || die "smoke test did not reach its end time, see $T/run.out"
        n=$(cat "$T"/log.demInterFoam.* | grep -c "^Time = " || true)
        say "smoke test $c passed ($n time steps on 2 cores, MPI: $WM_MPLIB)"
    done
}

case "$STEP" in
    check) check;;
    test)  smoke_test;;
    solver)
        # after unpacking an update kit over the package folder: rebuild only
        # the solver (OpenFOAM stays as installed), then the smoke test
        say "demInterFoam solver update -> $PREFIX"
        build_solver
        smoke_test
        say "SOLVER UPDATED. Next: ./run_cases.sh list"
        ;;
    all)
        say "demInterFoam cluster package install -> $PREFIX"
        check
        build_flex
        unpack_of
        build_thirdparty
        build_openfoam
        build_solver
        smoke_test
        say "ALL DONE. Next: ./run_cases.sh list"
        ;;
    *) die "unknown step '$STEP' (use: check | test | solver | nothing)";;
esac
