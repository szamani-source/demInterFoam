# Instructions for a Claude agent running this package on the cluster

You are on an offline HPC cluster. This package (`demInterFoam-cluster/`) must be installed and its cases
run, and the results collected into ONE small archive for the owner (Sia) to carry back. There is no
internet: everything needed is in this folder. Do the work yourself, step by step, and only ask the
person for things you cannot find out (account/partition names, quotas, which nodes to use).

Read `README.md` once for the overview. Then follow this order.

## 1. Learn the machine (read-only, 5 minutes)

- `module avail 2>&1 | head -200` (or `module spider gcc`, `module spider openmpi`): find a gcc >= 8 and an MPI
  (Open MPI, Intel MPI or MPICH). Prefer the cluster's own MPI over the bundled one.
- Scheduler: `command -v sbatch` (Slurm) or `qsub` (PBS). Slurm: `sinfo -s` for partitions, `sacctmgr show assoc user=$USER format=account,partition` for accounts.
- Cores per node: `sinfo -o "%P %c %m %l"` (Slurm) or ask.
- Space: `df -h $HOME` and the scratch file system (`echo $SCRATCH`, `/scratch/$USER`, ...). The build needs ~5 GB, the runs
  a few GB each (25 cases: plan ~120 GB). Put `RUN_DIR` on scratch if home is small.
- Check the transfer: `cd ..; sha256sum -c demInterFoam-cluster.tar.xz.sha256` if the checksum file came along.

## 2. Configure

Edit `config.sh` (not `config.local.sh`, which install.sh writes):
- `MODULES="gcc/XX openmpi/YY"` (exact names from `module avail`); empty if gcc/mpicc are already on PATH.
- `MPI=auto` normally. `MPI=bundled` only if there is no MPI module at all.
- `BUILD_JOBS` = cores you may use for compiling (on a login node keep it modest, e.g. 8; inside a compute job use all).
- `RUN_DIR` on scratch; `PARTITION`, `ACCOUNT`, `WALLTIME` (use the partition's maximum, e.g. 48:00:00 or 7-00:00:00),
  `MEM_PER_CPU` (2G is plenty), `EXTRA_JOB_LINES` for site-required lines (e.g. `#SBATCH --qos=...`).
- If the site requires `srun` instead of `mpirun`: `MPIRUN="srun -n {N}"`.

## 3. Install

```
./install.sh check      # must end with "prerequisites ok"
./install.sh            # 1-3 h; log in install.log, details in install/log.*
```
If login nodes forbid long compiles, run it in a job, e.g. `sbatch -n 16 -t 4:00:00 --wrap "BUILD_JOBS=16 ./install.sh"`
(add partition/account). The install resumes where it stopped when re-run (stage markers `install/.done_*`).
It ends with two 2-core smoke tests (continuum drop, DEM drop); both must print "passed". If they run on a login
node where MPI is not allowed, run `./install.sh test` inside a short job instead.

Troubleshooting the build:
- "g++ too old": load a newer gcc module, delete `install/` and re-run.
- zlib missing: load a zlib module (its include/lib must be visible to gcc), or ask the admins for zlib-devel.
- MPI detection wrong: set `MPI=openmpi|intelmpi|mpich` explicitly; with Intel MPI `I_MPI_ROOT` must be set by its module.
- OpenFOAM build incomplete: look at the first `error:` in `install/log.openfoam` (`grep -n "error" install/log.openfoam | head`).
  Re-running is safe. To force a full OpenFOAM rebuild, delete `install/.done_openfoam`; `OF_BUILD=full` builds everything.
- Solver build failed: `install/log.solver`. Never edit the solver source (`solver/`): its results must match the
  reference version (recorded in `solver/VERSION`). Fix the environment instead.

## 4. Run

```
./run_cases.sh list
./run_cases.sh submit            # all 25 cases, one job each, in list order; or name cases to run a subset
./run_cases.sh status            # latest saved time vs end time, per case
```

Priority: the four `nv*sb` cases (first in `cases/list.txt`) matter most. If the queue limits how many jobs can run
at once, submit those four first (`./run_cases.sh submit nv101sb_cpr12 nv178sb_cpr12 nv101sb_cpr16 nv178sb_cpr16`),
then the rest. If only part of the batch can be done, an `extract.sh` of the finished `nv*sb` cases is already useful.
- Jobs are restartable. On Slurm each job writes its state 10 min before the wall-time limit and resubmits itself
  (up to 10 times; `MAX_RESUBMIT`). After anything else (node failure, PBS limit): run `./run_cases.sh submit` again; finished
  cases are skipped, others continue from their last saved time.
- Cores: the `cores` column of `cases/list.txt` is a sensible default. More is fine for the 16-cells/R Nesic-Vodnik cases
  (200k cells: up to ~64 cores) and the 10-cells/R test-2 cases (64k cells: up to ~32). Avoid fewer than ~5k cells per core.
  Change with `NPROCS=32 ./run_cases.sh submit <case>`; a running case is re-decomposed automatically on its next start.
- Stop cleanly: `./run_cases.sh stop [case]` (the solver writes its state, then stops; `submit` continues it).
- Do NOT change the physics settings in the cases (`constant/`, `system/fvSchemes`, `fvSolution`, `.stages`, end times).
  Only `numberOfSubdomains` (done by the scripts) and, if really needed, `writeInterval` may change.
- Monitor: `./run_cases.sh status`; per case `runs/<case>/run.out` or `job.*.out`, and the solver log `log.demInterFoam.<n>`
  (`tail` it; each line block starts with `Time = `).

Troubleshooting runs:
- `FAILED` marker / `FOAM FATAL` in the log: report the last ~50 lines of the log in the results (extract does this);
  do not try to fix numerics by editing the case. Re-submitting once is fine if it looks like a node or file-system failure.
- Time step collapsing (deltaT < 1e-12) or `nan`: stop that case, keep going with the others, report it.
- MPI start-up errors: try `MPIRUN="srun -n {N}"` (Slurm) or check the MPI module matches the one used to build.

## 5. Extract and hand back

```
./extract.sh quick       # a few MB: logs tables + probes + settings (progress / debugging)
./extract.sh             # final: results_<date>_results.tar.gz (a few hundred MB for all 25 cases)
```
Give the person the path of the newest `results_*_results.tar.gz` (and the `quick` one if a case failed). That one
file is all that must be carried back. Do not delete `runs/` until the owner confirms the results arrived.

## Expected cost (estimates)

About 6,000 CPU-hours in total; the largest single cases `nv101sb_cpr16` ~730 CPU-h, `t2_cpr10_F1` and `t2m_cpr10_F1_*` ~600 CPU-h each.
Serial (1-core) runs also work (`NPROCS=1`).
Wall time with the default cores: ~1-2 days if all jobs run concurrently.
