#!/bin/bash
# demInterFoam cluster package: collect the results into one small archive to send back.
#
#   ./extract.sh                 results: per-step table from the logs, probes, settings, and the
#                                fields EXTRACT_FIELDS every EXTRACT_EVERY-th saved time (all fields at
#                                the last time). Tens of MB per case.
#   ./extract.sh quick           progress only: log table, probes, settings (a few MB in total)
#   ./extract.sh [quick] case..  only the named cases
#
# Works while cases are still running (it takes what is saved so far). The mesh is not included
# (it is identical to the one the cases were made with). Output: results_<date>_<mode>.tar.gz
# in the package folder. Send that one file back.
PKG_DIR="$(cd "$(dirname "$0")" && pwd)"; export PKG_DIR
. "$PKG_DIR/scripts/env.sh"
EXTRACT_EVERY="${EXTRACT_EVERY:-5}"        # every 5th saved time (the cases save every 2 s real time)
LOG_EVERY="${LOG_EVERY:-10}"               # one row per 10 time steps in the log table
POST_TIMES="${POST_TIMES:-2000}"           # postProcessing files over 5 MB: keep 2000 evenly spaced times
mode=results
if [ "$1" = quick ] || [ "$1" = results ]; then mode="$1"; shift; fi
[ -d "$RUN_DIR" ] || { echo "no run folder $RUN_DIR"; exit 1; }
OUT="$PKG_DIR/results_$(date +%Y%m%d_%H%M)_$mode"
mkdir -p "$OUT"
if [ $# -gt 0 ]; then sel="$*"; else sel=$(cd "$RUN_DIR" && ls -d */ 2>/dev/null | tr -d /); fi
isnum() { echo "$1" | grep -qE '^[0-9.eE+-]+$'; }

# Per-step table from a solver log: time, deltaT, evaporation rate, liquid volume, crust solids,
# locked cells, max Courant. Every LOG_EVERY-th step plus every step where the crust changes state.
log_table() {
    awk -v every="$LOG_EVERY" '
      BEGIN { print "# time deltaT mDot[kg/s] liquidVolume[m3] crustSolids lockedCells CoMax" }
      /^Courant Number mean:/ { co = $NF }
      /^deltaT = / { dt = $3 }
      /^Evaporation: mDot = / { md = $4; for (i = 1; i <= NF; i++) if ($i == "volume") lv = $(i+2) }
      /^suspension: crust solids/ { cs = $4; sub(",", "", cs); lk = $5 }
      /^Time = / { if (t != "" && (n % every == 0 || lk != lklast)) { print t, dt, md, lv, cs, lk, co; lklast = lk }
                   n++; t = $3 }
      END { if (t != "") print t, dt, md, lv, cs, lk, co }'
}

for c in $sel; do
    d="$RUN_DIR/$c"; [ -f "$d/system/controlDict" ] || continue
    echo "== $c"
    o="$OUT/$c"; mkdir -p "$o/logs"
    ( cd "$d"
      cp -p .ncores .solver .stages .endTime DONE FAILED params.json run.out job*.out "$o/" 2>/dev/null
      cp -rp system "$o/"
      mkdir -p "$o/constant"; find constant -maxdepth 1 -type f -exec cp -p {} "$o/constant/" \;
      if [ -d postProcessing ]; then
          cp -rp postProcessing "$o/"
          # per-step monitor files grow to GB in long particle runs (particles.dat holds every particle at every
          # step): keep at most POST_TIMES evenly spaced times (all rows of each kept time) plus the last time
          find "$o/postProcessing" -type f -size +5M | while read -r f; do
              awk -v keep="$POST_TIMES" '
                  NR == FNR { if ($1 !~ /^#/ && $1 != last) { n++; last = $1 }; next }
                  FNR == 1 { k = int((n + keep - 1)/keep); if (k < 1) k = 1; i = 0; last = "" }
                  $1 ~ /^#/ { print; next }
                  { if ($1 != last) { i++; last = $1 } ; if ((i - 1) % k == 0 || i == n) print }
              ' "$f" "$f" > "$f.thin" && mv "$f.thin" "$f"
          done
      fi
      for L in log.*; do
          [ -f "$L" ] || continue
          case "$L" in
              log.*DemInterFoam.*|log.demInterFoam.*)
                  log_table < "$L" | gzip > "$o/logs/$L.table.gz"
                  { head -300 "$L"; echo "..."; tail -300 "$L"; } | gzip > "$o/logs/$L.headtail.gz";;
              *) [ "$(stat -c %s "$L")" -lt 1000000 ] && cp -p "$L" "$o/logs/";;
          esac
      done
    )
    if [ "$mode" = results ]; then
        if [ -d "$d/processor0" ]; then src="$d/processor0"; else src="$d"; fi
        times=$(ls -1 "$src" | while read -r t; do isnum "$t" && echo "$t"; done | sort -g)
        last=$(echo "$times" | tail -1)
        pick=$(echo "$times" | awk -v e="$EXTRACT_EVERY" -v l="$last" '(NR-1) % e == 0 || $1 == l')
        # particle cases: the particles (small) are kept at every saved time
        lag=0; [ -n "$last" ] && [ -d "$src/$last/lagrangian" ] && lag=1
        if [ -d "$d/processor0" ] && [ -n "$pick" ]; then
            tl=$(echo "$pick" | tr '\n' ',' | sed 's/,$//')
            echo "   reconstructing times $tl"
            ( cd "$d" && reconstructPar -time "$tl" -fields "($EXTRACT_FIELDS)" > log.reconstructPar.extract 2>&1
              reconstructPar -latestTime > log.reconstructPar.extractLatest 2>&1
              if [ $lag = 1 ]; then reconstructPar -newTimes -fields "(alpha.water)" > log.reconstructPar.extractLagrangian 2>&1; fi ) \
              || echo "   WARNING: reconstructPar reported an error (see $d/log.reconstructPar.extract*)"
        fi
        if [ $lag = 1 ]; then
            for t in $times; do
                [ -d "$d/$t/lagrangian" ] && mkdir -p "$o/$t" && cp -rp "$d/$t/lagrangian" "$o/$t/"
            done
        fi
        for t in $pick; do
            mkdir -p "$o/$t"
            if [ "$t" = "$last" ]; then
                find "$d/$t" -maxdepth 1 -type f -exec cp -p {} "$o/$t/" \;
            else
                for f in $EXTRACT_FIELDS; do cp -p "$d/$t/$f" "$d/$t/$f.gz" "$o/$t/" 2>/dev/null; done
            fi
            [ -d "$d/$t/uniform" ] && cp -rp "$d/$t/uniform" "$o/$t/"
            [ -d "$d/$t/lagrangian" ] && cp -rp "$d/$t/lagrangian" "$o/$t/"
        done
        echo "   $(echo "$pick" | wc -w) of $(echo "$times" | wc -w) saved times, last $last"
    fi
done

{ echo "date: $(date)"; echo "host: $(hostname)"; echo "solver: $(cat "$PKG_DIR/solver/VERSION" 2>/dev/null)"
  echo "mpi: $WM_MPLIB $(command -v mpirun)"; echo "compiler: $(g++ --version 2>/dev/null | head -1)"
  "$PKG_DIR/run_cases.sh" status 2>/dev/null; } > "$OUT/ENVIRONMENT.txt"

tar czf "$OUT.tar.gz" -C "$PKG_DIR" "$(basename "$OUT")" && rm -rf "$OUT"
echo "results archive: $OUT.tar.gz ($(du -h "$OUT.tar.gz" | cut -f1))"
