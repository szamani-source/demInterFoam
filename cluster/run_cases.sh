#!/bin/bash
# demInterFoam cluster package: run the cases.
#
#   ./run_cases.sh list                 the cases, their core counts and cost estimates
#   ./run_cases.sh submit [case ...]    submit jobs (all cases in cases/list.txt, or the ones named)
#   ./run_cases.sh local  [case ...]    run here, one after another (no scheduler)
#   ./run_cases.sh status               progress of every case in the run folder
#   ./run_cases.sh stop   [case ...]    make running cases write their state and stop (continue later)
#
# Cases are copied to $RUN_DIR/<case> the first time. Running "submit" again is safe: finished
# cases are skipped, and unfinished ones continue from their last saved time.
# Slurm jobs stop cleanly 10 min before the wall-time limit (the solver writes its state) and
# resubmit themselves, up to MAX_RESUBMIT times.
PKG_DIR="$(cd "$(dirname "$0")" && pwd)"; export PKG_DIR
. "$PKG_DIR/config.sh"
MAX_RESUBMIT="${MAX_RESUBMIT:-10}"
LIST="$PKG_DIR/cases/list.txt"
# all case lists: list.txt of the package plus list_*.txt of update kits
lists() { cat "$PKG_DIR"/cases/list.txt "$PKG_DIR"/cases/list_*.txt 2>/dev/null; }
cmd="${1:-list}"; shift || true

die() { echo "ERROR: $*" >&2; exit 1; }

# list.txt columns: name  cores  solver  cpu_hours  description
cases_in_list() { lists | grep -v '^\s*#' | awk 'NF{print $1}'; }
field() { lists | grep -v '^\s*#' | awk -v n="$1" -v c="$2" '$1==n{print $c}'; }

scheduler() {
    if [ "$SCHEDULER" != auto ]; then echo "$SCHEDULER"; return; fi
    if command -v sbatch >/dev/null 2>&1; then echo slurm
    elif command -v qsub >/dev/null 2>&1; then echo pbs
    else echo none; fi
}

latest_time() {  # latest saved time of a case (decomposed or not)
    local d="$1" t
    t=$( (ls -1 "$d"/processor0 2>/dev/null; ls -1 "$d" 2>/dev/null) | grep -E '^[0-9.eE+-]+$' | sort -g | tail -1)
    echo "${t:-0}"
}
end_time() { [ -f "$1/.endTime" ] && { cat "$1/.endTime"; return; }; sed -n 's/^\s*endTime\s\+\([^;]*\);.*/\1/p' "$1/system/controlDict" | head -1; }

prepare() {  # copy case to the run folder, set the core count
    local c="$1" n d
    [ -d "$PKG_DIR/cases/$c" ] || die "no case '$c' in $PKG_DIR/cases"
    d="$RUN_DIR/$c"; mkdir -p "$RUN_DIR"
    [ -d "$d" ] || cp -r "$PKG_DIR/cases/$c" "$d"
    n="${NPROCS:-$(field "$c" 2)}"; n="${n:-4}"
    echo "$n" > "$d/.ncores"
    field "$c" 3 > "$d/.solver"
    echo "$d"
}

write_job() {  # job script for one case
    local c="$1" d="$2" n s sch lines l
    n=$(cat "$d/.ncores"); s=$(scheduler)
    {
        echo "#!/bin/bash"
        if [ "$s" = slurm ]; then
            echo "#SBATCH --job-name=dif_$c"
            echo "#SBATCH --ntasks=$n"
            echo "#SBATCH --time=$WALLTIME"
            echo "#SBATCH --output=$d/job.%j.out"
            echo "#SBATCH --signal=B:USR1@600"
            [ -n "$MEM_PER_CPU" ] && echo "#SBATCH --mem-per-cpu=$MEM_PER_CPU"
            [ -n "$PARTITION" ] && echo "#SBATCH --partition=$PARTITION"
            [ -n "$ACCOUNT" ] && echo "#SBATCH --account=$ACCOUNT"
        elif [ "$s" = pbs ]; then
            echo "#PBS -N dif_$c"
            echo "#PBS -l select=1:ncpus=$n:mpiprocs=$n"
            echo "#PBS -l walltime=$WALLTIME"
            echo "#PBS -j oe"
            echo "#PBS -o $d/job.out"
            [ -n "$PARTITION" ] && echo "#PBS -q $PARTITION"
            [ -n "$ACCOUNT" ] && echo "#PBS -P $ACCOUNT"
        fi
        if [ -n "$EXTRA_JOB_LINES" ]; then
            IFS=';' read -ra lines <<< "$EXTRA_JOB_LINES"
            for l in "${lines[@]}"; do echo "$l" | sed 's/^ *//'; done
        fi
        echo "export PKG_DIR=\"$PKG_DIR\" MAX_RESUBMIT=$MAX_RESUBMIT SCHEDULER_KIND=$s"
        echo "exec \"$PKG_DIR/scripts/runcase.sh\" \"$d\""
    } > "$d/job.sh"
    chmod +x "$d/job.sh"
}

case "$cmd" in
list)
    [ -f "$LIST" ] || die "no $LIST"
    printf '%-22s %6s  %-26s %9s  %s\n' case cores solver CPU-hours description
    lists | grep -v '^\s*#' | awk 'NF{d=""; for(i=5;i<=NF;i++) d=d" "$i; printf "%-22s %6s  %-26s %9s %s\n",$1,$2,$3,$4,d}'
    echo; echo "scheduler: $(scheduler)   run folder: $RUN_DIR"
    ;;
submit|local)
    [ $# -gt 0 ] && sel="$*" || sel=$(cases_in_list)
    s=$(scheduler); [ "$cmd" = local ] && s=none
    for c in $sel; do
        d=$(prepare "$c") || exit 1
        if [ -f "$d/DONE" ]; then echo "$c: finished already, skipped"; continue; fi
        if [ -f "$d/.jobid" ] && [ "$s" != none ]; then
            j=$(cat "$d/.jobid")
            if { [ "$s" = slurm ] && squeue -h -j "$j" 2>/dev/null | grep -q .; } || \
               { [ "$s" = pbs ] && qstat "$j" >/dev/null 2>&1; }; then
                echo "$c: job $j still queued/running, skipped"; continue
            fi
        fi
        write_job "$c" "$d"
        echo 0 > "$d/.resubmits"
        case "$s" in
            slurm) j=$(sbatch --parsable "$d/job.sh") && echo "$j" > "$d/.jobid" && echo "$c: submitted Slurm job $j ($(cat "$d/.ncores") cores)";;
            pbs)   j=$(qsub "$d/job.sh") && echo "$j" > "$d/.jobid" && echo "$c: submitted PBS job $j ($(cat "$d/.ncores") cores)";;
            none)  echo "$c: running here on $(cat "$d/.ncores") cores (log: $d/run.out)"
                   rc=0; SCHEDULER_KIND=none "$PKG_DIR/scripts/runcase.sh" "$d" > "$d/run.out" 2>&1 || rc=$?
                   case $rc in
                       0) echo "$c: finished";;
                       3) echo "$c: stopped on request at time $(latest_time "$d"); run again to continue";;
                       *) echo "$c: stopped before the end (error), see $d/run.out";;
                   esac;;
        esac
    done
    ;;
status)
    [ -d "$RUN_DIR" ] || die "no run folder $RUN_DIR yet"
    printf '%-22s %-10s %12s %12s %7s  %s\n' case state latest_time end_time percent last_log_line
    for d in "$RUN_DIR"/*/; do
        d=${d%/}; c=$(basename "$d"); [ -f "$d/system/controlDict" ] || continue
        t=$(latest_time "$d"); e=$(end_time "$d")
        st=waiting; [ -f "$d/.running" ] && st=running; [ -f "$d/DONE" ] && st=finished; [ -f "$d/FAILED" ] && st=FAILED
        lg=$(ls -t "$d"/log.*DemInterFoam* "$d"/log.demInterFoam* 2>/dev/null | head -1)
        tl=""; [ -n "$lg" ] && tl=$(grep '^Time = ' "$lg" | tail -1)
        p=$(awk -v t="$t" -v e="$e" 'BEGIN{if(e>0) printf "%.1f", 100*t/e; else print "?"}')
        printf '%-22s %-10s %12s %12s %6s%%  %s\n' "$c" "$st" "$t" "$e" "$p" "$tl"
    done
    ;;
stop)
    [ $# -gt 0 ] && sel="$*" || sel=$(cd "$RUN_DIR" && ls -d */ 2>/dev/null | tr -d /)
    for c in $sel; do
        d="$RUN_DIR/$c"; [ -f "$d/.running" ] || continue
        j=$(cat "$d/.jobid" 2>/dev/null)
        if [ -n "$j" ] && [ "$(scheduler)" = slurm ] && squeue -h -j "$j" 2>/dev/null | grep -q .; then
            echo 99 > "$d/.resubmits"; scancel -b -s USR1 "$j" && echo "$c: asked Slurm job $j to write and stop"
        elif kill -0 "$(cat "$d/.running")" 2>/dev/null; then
            kill -USR1 "$(cat "$d/.running")" && echo "$c: asked the run to write and stop"
        else
            echo "$c: cannot reach the run from here (on PBS use: qsig -s USR1 <job>)"
        fi
    done
    ;;
*) die "unknown command '$cmd' (list | submit | local | status | stop)";;
esac
