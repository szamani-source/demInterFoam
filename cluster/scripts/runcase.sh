#!/bin/bash
# Run (or continue) one case: decompose if needed, run the solver in parallel from the latest
# saved time, mark DONE at the end time. Called by the job scripts and by "run_cases.sh local".
#   scripts/runcase.sh <case-dir>
set -o pipefail
d="$1"; [ -d "$d" ] || { echo "no case dir $d"; exit 1; }
PKG_DIR="${PKG_DIR:-$(cd "$(dirname "$0")/.." && pwd)}"; export PKG_DIR
. "$PKG_DIR/scripts/env.sh"
command -v decomposePar >/dev/null || { echo "OpenFOAM environment not found: run install.sh first"; exit 1; }
cd "$d" || exit 1
N=$(cat .ncores); SOLVER=$(cat .solver); SOLVER="${SOLVER:-demInterFoam}"
MAX_RESUBMIT="${MAX_RESUBMIT:-10}"
echo "== $(date '+%F %T') case $(basename "$d"): $SOLVER on $N cores, host $(hostname)"
rm -f FAILED; echo $$ > .running
trap 'rm -f .running' EXIT

latest() { ( ls -1 processor0 2>/dev/null; ls -1 . ) | grep -E '^[0-9.eE+-]+$' | sort -g | tail -1; }
endT=$(foamDictionary -entry endTime -value system/controlDict)

# ---- decomposition (first run, or a different core count than last time)
nproc_dirs=$(ls -d processor[0-9]* 2>/dev/null | wc -l)
if [ "$N" = 1 ]; then
    # serial run: no decomposition (bring a decomposed case back first)
    if [ "$nproc_dirs" -gt 0 ]; then
        echo "serial run of a decomposed case: reconstructing the latest time"
        reconstructPar -latestTime > log.reconstructPar.redecompose 2>&1 || { echo "reconstructPar failed"; touch FAILED; exit 1; }
        rm -rf processor[0-9]*
    fi
elif [ "$nproc_dirs" != "$N" ]; then
    if [ "$nproc_dirs" -gt 0 ]; then
        echo "core count changed ($nproc_dirs -> $N): reconstructing the latest time and re-decomposing"
        reconstructPar -latestTime > log.reconstructPar.redecompose 2>&1 || { echo "reconstructPar failed"; touch FAILED; exit 1; }
        rm -rf processor[0-9]*
        foamDictionary -entry numberOfSubdomains -set "$N" system/decomposeParDict > /dev/null 2>&1
        decomposePar -latestTime > log.decomposePar 2>&1 || { echo "decomposePar failed"; touch FAILED; exit 1; }
    else
        foamDictionary -entry numberOfSubdomains -set "$N" system/decomposeParDict > /dev/null 2>&1
        decomposePar -force > log.decomposePar 2>&1 || { echo "decomposePar failed, see log.decomposePar"; touch FAILED; exit 1; }
    fi
fi
foamDictionary -entry startFrom -set latestTime system/controlDict > /dev/null 2>&1
foamDictionary -entry stopAt -set endTime system/controlDict > /dev/null 2>&1
foamDictionary -entry runTimeModifiable -set true system/controlDict > /dev/null 2>&1

# ---- stages: optional file .stages, lines "<time> <dictionary> <entry> <value>": run to <time>,
# then set <entry> in <dictionary> (e.g. constant/suspensionProperties cMax 0.42) and continue.
[ -f .endTime ] || echo "$endT" > .endTime
finalEnd=$(cat .endTime)
ge() { awk -v a="$1" -v b="$2" 'BEGIN{exit !(a >= b*(1-1e-6) - 1e-12)}'; }
apply_stages() {  # apply every stage edit whose time has been reached (idempotent)
    [ -f .stages ] || return 0
    local ts f e v t; t=$(latest)
    while read -r ts f e v; do
        [ -z "$ts" ] && continue; case "$ts" in \#*) continue;; esac
        if ge "$t" "$ts"; then foamDictionary -entry "$e" -set "$v" "$f" > /dev/null 2>&1 && echo "stage $ts: $f $e = $v"; fi
    done < .stages
}
next_target() {
    local ts f e v t; t=$(latest)
    if [ -f .stages ]; then
        while read -r ts f e v; do
            [ -z "$ts" ] && continue; case "$ts" in \#*) continue;; esac
            if ! ge "$t" "$ts"; then echo "$ts"; return; fi
        done < .stages
    fi
    echo "$finalEnd"
}

MPICMD=${MPIRUN//\{N\}/$N}
stop_and_resubmit() {
    echo "== $(date '+%F %T') stop requested (wall-time limit or ./run_cases.sh stop): asking the solver to write and stop"
    foamDictionary -entry stopAt -set writeNow system/controlDict > /dev/null 2>&1
    wait "$PID"
    foamDictionary -entry stopAt -set endTime system/controlDict > /dev/null 2>&1
    local r; r=$(cat .resubmits 2>/dev/null || echo 0)
    if [ "${SCHEDULER_KIND:-none}" = slurm ] && [ "$r" -lt "$MAX_RESUBMIT" ]; then
        echo $((r+1)) > .resubmits
        j=$(sbatch --parsable job.sh) && echo "$j" > .jobid && echo "resubmitted as job $j ($((r+1))/$MAX_RESUBMIT)"
    else
        echo "not resubmitted: run ./run_cases.sh submit again to continue"
    fi
    exit 3
}
trap stop_and_resubmit USR1 TERM

while true; do
    apply_stages
    target=$(next_target)
    foamDictionary -entry endTime -set "$target" system/controlDict > /dev/null 2>&1
    # each start gets its own log: log.<solver>.1, .2, ...
    k=1; while [ -e "log.$SOLVER.$k" ]; do k=$((k+1)); done
    LOGF="log.$SOLVER.$k"
    echo "== $(date '+%F %T') running from time $(latest) to $target (final end $finalEnd), log $LOGF"
    if [ "$N" = 1 ]; then "$SOLVER" > "$LOGF" 2>&1 &
    else $MPICMD "$SOLVER" -parallel > "$LOGF" 2>&1 &
    fi
    PID=$!
    wait "$PID"; rc=$?
    t=$(latest)
    if ! ge "$t" "$target"; then
        echo "== $(date '+%F %T') solver stopped (exit code $rc) at time $t before $target; last lines of $LOGF:"
        tail -20 "$LOGF"
        grep -qE "FOAM FATAL|Floating point exception|Segmentation fault|\bnan\b" "$LOGF" && touch FAILED
        exit 1
    fi
    if ge "$t" "$finalEnd"; then
        touch DONE
        echo "== $(date '+%F %T') finished: reached end time $finalEnd"
        exit 0
    fi
done
