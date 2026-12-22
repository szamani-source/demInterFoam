# demInterFoam cluster package

A Claude agent on the cluster can do all of this: see `CLAUDE.md`.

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
tar xJf demInterFoam-cluster.tar.xz && cd demInterFoam-cluster
nano config.sh                 # modules, cores, scheduler settings (see the comments in the file)

./install.sh check             # 10 s: checks compiler, MPI, zlib, flex
./install.sh                   # 1-3 h: builds OpenFOAM + solver, then a 2-core smoke test
./run_cases.sh list            # the cases and their sizes
./run_cases.sh submit          # submits one job per case (Slurm or PBS); or ./run_cases.sh local
./run_cases.sh status          # progress
./extract.sh                   # results_<date>_results.tar.gz -> send this file back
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
- `./run_cases.sh stop [case]` makes running cases write their state and stop; `submit` continues them.
- You can run only some cases: `./run_cases.sh submit nv101_cpr12 t2_cpr10_F1`.

## Cases

See `cases/list.txt` (cores and CPU-hour estimates; about 6,000 CPU-hours in total for 25 cases, the biggest single
run ~730). The list is in run order: the four `nv*sb` cases come first. Every case ships with its mesh and initial fields, ready to run.

| case | what |
|---|---|
| `nv101sb_cpr12`, `nv178sb_cpr12`, `nv101sb_cpr16`, `nv178sb_cpr16` | **run first.** Nesic-Vodnik drops with the newest physics (solver v0.7.2): crust physics plus capillary suction through the crust, bulk boiling and the water limit, 12 and 16 cells per radius, 101 C to 180 s and 178 C to 90 s real time |
| `nv101_cpr12`, `nv178_cpr12` | Nesic-Vodnik colloidal-silica drop in 101 C and 178 C air, 12 cells per drop radius |
| `nv101_cpr16`, `nv178_cpr16` | the same at 16 cells per radius (grid convergence of the gas-side heat transfer) |
| `t2_cpr5_F1/5/20/50` | M3 test-2 drying drop (50 um water drop, 58 x 3 um silica, explicit DEM, 150 C still air) at real surface tension, 5 cells per radius, drying acceleration F = 1 (none), 5, 20, 50 |
| `t2_cpr10_F1/5/20/50` | the same at 10 cells per radius |
| `t2m_cpr10_F1_*`, `t2m_cpr10_F20_*`, `t2m_cpr5_F1_*` | four-method comparison: the same drop with coarse-grained DEM (`cg2`), MP-PIC (`mppic2`) and the continuum suspension (`cont`); DEM is the matching `t2_*` case |

Nesic-Vodnik cases: validated demInterFoam defaults (paraboloid curvature, potential surface-tension force,
geometric PLIC face fraction), continuum suspension with crust, Knudsen diffusion, crust-limited evaporation
and radiation (the `nv*sb` cases add capillary suction, boiling and the water limit); the lock switches to the gel point (cMax 0.42) at 30 s real time (file `.stages`).
Test-2 cases: crust module and all particle physics (heat, lubrication, van der Waals, DLVO, liquid bridges,
Brownian motion), symmetry images in the contact search.

## Results to send back

`./extract.sh` writes one archive (`results_<date>_results.tar.gz`). It holds a compact table of each solver
log (one row per 10 time steps), the probe data, the settings, selected fields every 10 s of real time
(Nesic-Vodnik) or every 5th save (test 2), all particles at every save, and everything at the last time.
Expect a few hundred MB for all 25 cases. Full solver logs and the mesh stay on the cluster.
`./extract.sh quick` is a few MB (logs and probes only) if you want to send progress early.

## If something fails

- `install.log` and `install/log.*` (the end of the failing log shows the error)
- per case: `runs/<case>/run.out` or `job.*.out`, and `log.demInterFoam.<n>`
- `./extract.sh quick` collects all of these; send that archive.
