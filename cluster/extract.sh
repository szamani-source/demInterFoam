#!/bin/bash
# demInterFoam cluster package: collect the results into one archive to send back.
#
#   ./extract.sh             full: logs, post-processing data, settings, mesh, and the fields
#                            (EXTRACT_FIELDS at every saved time, all fields at the last time)
#   ./extract.sh quick       small progress archive: logs, post-processing data, settings only
#   ./extract.sh full [case ...]   only the named cases
#
# Works while cases are still running (it takes what is saved so far).
# Output: results_<date>_<mode>.tar.gz in the package folder. Send that file back.
set -o pipefail
PKG_DIR="$(cd "$(dirname "$0")" && pwd)"; export PKG_DIR
. "$PKG_DIR/scripts/env.sh"
mode="${1:-full}"; shift || true
case "$mode" in quick|full) ;; *) set -- "$mode" "$@"; mode=full;; esac
[ -d "$RUN_DIR" ] || { echo "no run folder $RUN_DIR"; exit 1; }
stamp=$(date +%Y%m%d_%H%M)
OUT="$PKG_DIR/results_${stamp}_$mode"
mkdir -p "$OUT"
if [ $# -gt 0 ]; then sel="$*"; else sel=$(cd "$RUN_DIR" && ls -d */ 2>/dev/null | tr -d /); fi
isnum() { echo "$1" | grep -qE '^[0-9.eE+-]+$'; }

for c in $sel; do
    d="$RUN_DIR/$c"; [ -f "$d/system/controlDict" ] || continue
    echo "== $c"
    o="$OUT/$c"; mkdir -p "$o"
    ( cd "$d"
      cp -p log.* job*.out run.out .ncores .solver DONE FAILED params.json "$o/" 2>/dev/null
      cp -rp system "$o/"
      mkdir -p "$o/constant"; find constant -maxdepth 1 -type f -exec cp -p {} "$o/constant/" \;
      [ -d postProcessing ] && cp -rp postProcessing "$o/"
      [ -d post ] && cp -rp post "$o/"
    )
    if [ "$mode" = full ]; then
        cp -rp "$d/constant/polyMesh" "$o/constant/" 2>/dev/null
        if [ -d "$d/processor0" ]; then
            echo "   reconstructing saved times (fields: $EXTRACT_FIELDS)"
            ( cd "$d" && reconstructPar -newTimes -fields "($EXTRACT_FIELDS)" > log.reconstructPar.extract 2>&1
              reconstructPar -latestTime > log.reconstructPar.extractLatest 2>&1 ) \
              || echo "   WARNING: reconstructPar reported an error (see $d/log.reconstructPar.extract*)"
        fi
        times=$(ls -1 "$d" | while read -r t; do isnum "$t" && echo "$t"; done | sort -g)
        last=$(echo "$times" | tail -1)
        for t in $times; do
            mkdir -p "$o/$t"
            if [ "$t" = "$last" ] || [ "$t" = 0 ]; then
                cp -rp "$d/$t/." "$o/$t/"
            else
                for f in $EXTRACT_FIELDS; do [ -f "$d/$t/$f" ] && cp -p "$d/$t/$f" "$o/$t/"; done
                [ -d "$d/$t/uniform" ] && cp -rp "$d/$t/uniform" "$o/$t/"
                [ -d "$d/$t/lagrangian" ] && cp -rp "$d/$t/lagrangian" "$o/$t/"
            fi
        done
        echo "   $(echo "$times" | wc -w) saved times, last $last"
    fi
done

# environment record, useful for debugging
{ echo "date: $(date)"; echo "host: $(hostname)"; echo "solver: $(cat "$PKG_DIR/solver/VERSION" 2>/dev/null)"
  echo "mpi: $WM_MPLIB $(command -v mpirun)"; echo "compiler: $(g++ --version | head -1)"
  [ -x "$PKG_DIR/run_cases.sh" ] && "$PKG_DIR/run_cases.sh" status 2>/dev/null; } > "$OUT/ENVIRONMENT.txt"

tar czf "$OUT.tar.gz" -C "$PKG_DIR" "$(basename "$OUT")" && rm -rf "$OUT"
echo "results archive: $OUT.tar.gz ($(du -h "$OUT.tar.gz" | cut -f1))"
