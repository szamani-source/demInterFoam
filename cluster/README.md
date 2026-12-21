# demInterFoam cluster package

Everything needed to build and run the demInterFoam cases on a cluster that has no OpenFOAM:
the OpenFOAM v2606 source, the ThirdParty sources it needs (scotch, and Open MPI as a fallback),
flex, the solver source (`solver/`, version in `solver/VERSION`), and ready-to-run cases (`cases/`).
No internet access and no Python are needed on the cluster.

## What the cluster needs

- Linux x86_64 with `gcc`/`g++` 8 or newer, `make`, zlib development files (`zlib.h`), `m4`
- an MPI with `mpicc` (Open MPI, Intel MPI or MPICH), usually from a module. Without one,
  set `MPI=bundled` in `config.sh` and the package builds its own Open MPI.
- ~5 GB for the build, plus space for the runs (a few GB per case)

## Three steps

```bash
tar xzf demInterFoam-cluster.tar.gz && cd demInterFoam-cluster
nano config.sh                 # modules, cores, scheduler settings (see the comments in the file)

./install.sh check             # 10 s: checks compiler, MPI, zlib, flex
./install.sh                   # 1-3 h: builds OpenFOAM + solver, then a 2-core smoke test
./run_cases.sh list            # the cases and their sizes
./run_cases.sh submit          # submits one job per case (Slurm or PBS); or ./run_cases.sh local
./run_cases.sh status          # progress
./extract.sh                   # results_<date>_full.tar.gz -> send this file back
```

Run `install.sh` on a login node, or inside an interactive job if long compiles are not allowed
on login nodes (for example `srun -n 16 --time=3:00:00 --pty bash`, then `BUILD_JOBS=16 ./install.sh`).
If it stops, fix the cause and run it again: it continues where it stopped.

## Running

- Every case runs in `$RUN_DIR/<case>` (default `runs/`; point `RUN_DIR` at scratch space if home is small).
- Jobs are restartable. On Slurm a job writes its state 10 minutes before the wall-time limit and
  resubmits itself (up to 10 times). On PBS, or if a job died, run `./run_cases.sh submit` again:
  finished cases are skipped and the others continue from their last saved time.
- The core count can change between restarts (`NPROCS=64 ./run_cases.sh submit nv101_cpr16`).
- Some sites start MPI programs with `srun` instead of `mpirun`: set `MPIRUN="srun -n {N}"` in `config.sh`.
- `./extract.sh quick` makes a small archive (logs and monitoring data only) if you want to send
  progress before the runs finish.

## Cases

See `cases/list.txt`. CPU-hours are estimates from the cloud runs.

| case | what |
|---|---|
| `nv101_cpr12`, `nv178_cpr12` | Nesic-Vodnik colloidal-silica drop in 101 C and 178 C air, 12 cells per drop radius |
| `nv101_cpr16`, `nv178_cpr16` | the same at 16 cells per radius (grid convergence of the gas-side heat transfer) |

All use the validated demInterFoam defaults (paraboloid curvature, potential surface-tension force,
geometric PLIC face fraction), the continuum suspension with crust, Knudsen diffusion, crust-limited
evaporation and radiation; the lock switches to the gel point (cMax 0.42) at 30 s real time (file `.stages`).

## If something fails

- `install.log` and `install/log.*` (the end of the failing log shows the error)
- per case: `runs/<case>/run.out` or `job.*.out`, and `log.demInterFoam.<n>`
- `./extract.sh quick` collects all of these; send that archive.
