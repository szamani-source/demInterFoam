# Sourced by install.sh, run_cases.sh, the job scripts and extract.sh.
# Loads the modules, then (if built) the OpenFOAM v2606 environment and the solver paths.
# You can also source it yourself:  source <package>/scripts/env.sh
PKG_DIR="${PKG_DIR:-$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)}"
. "$PKG_DIR/config.sh"
[ -f "$PKG_DIR/config.local.sh" ] && . "$PKG_DIR/config.local.sh"   # written by install.sh

if [ -n "$MODULES" ] && command -v module >/dev/null 2>&1; then
    for m in $MODULES; do module load "$m" || echo "WARNING: module load $m failed" >&2; done
fi

OF_DIR="$PREFIX/OpenFOAM-v2606"
export PATH="$PREFIX/tools/bin:$PATH"
[ -d "$PREFIX/tools/include" ] && export CPATH="$PREFIX/tools/include${CPATH:+:$CPATH}"
[ -d "$PREFIX/tools/lib" ] && export LIBRARY_PATH="$PREFIX/tools/lib${LIBRARY_PATH:+:$LIBRARY_PATH}"

if [ -f "$OF_DIR/etc/bashrc" ]; then
    # OpenFOAM's bashrc returns non-zero on harmless warnings; don't let set -e kill us
    set +eu
    . "$OF_DIR/etc/bashrc" WM_COMPILER="$COMPILER" > /dev/null 2>&1
    export FOAM_USER_APPBIN="$PREFIX/demInterFoam/bin"
    export FOAM_USER_LIBBIN="$PREFIX/demInterFoam/lib"
    export PATH="$FOAM_USER_APPBIN:$PATH"
    export LD_LIBRARY_PATH="$FOAM_USER_LIBBIN${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
    if [ "$(id -u)" = 0 ]; then export OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1; fi
fi
