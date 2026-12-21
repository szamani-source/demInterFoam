# demInterFoam cluster package: settings. Edit this file, then run ./install.sh.
# Every value can also be given on the command line, e.g.  BUILD_JOBS=32 ./install.sh

# Where OpenFOAM and the solver are built (about 4 GB). Default: install/ inside the package.
PREFIX="${PREFIX:-$PKG_DIR/install}"

# Where the cases run (one sub-folder per case). Default: runs/ inside the package.
# Point it at scratch space if your home quota is small.
RUN_DIR="${RUN_DIR:-$PKG_DIR/runs}"

# Modules to load before building and running (space separated), e.g. "gcc/12.2.0 openmpi/4.1.5".
# Leave empty if gcc, make and mpicc are already on the PATH.
MODULES="${MODULES:-}"

# Compiler: Gcc (default) or Clang or Icx (Intel oneAPI).
COMPILER="${COMPILER:-Gcc}"

# MPI: auto | openmpi | intelmpi | mpich | bundled
#   auto     detects the mpicc on the PATH (Open MPI, Intel MPI or MPICH)
#   bundled  builds the Open MPI 4.1.2 that ships in this package (no system MPI needed;
#            fine on one node, slower than the cluster's own MPI across nodes)
MPI="${MPI:-auto}"

# Parallel make jobs for the build (number of cores you can use while building).
BUILD_JOBS="${BUILD_JOBS:-8}"

# OpenFOAM build: minimal (the libraries plus the ~15 utilities the cases need, ~1/2 the time)
# or full (everything, as ./Allwmake).
OF_BUILD="${OF_BUILD:-minimal}"

# ---- running -------------------------------------------------------------
# Scheduler: auto | slurm | pbs | none (none = run on this machine, one case after another)
SCHEDULER="${SCHEDULER:-auto}"

# Cores per case. Empty = the value in cases/list.txt for each case.
NPROCS="${NPROCS:-}"

# Command that starts an MPI program on N cores. {N} is replaced by the core count.
# Default "mpirun -np {N}". Some Slurm sites want "srun -n {N}".
MPIRUN="${MPIRUN:-mpirun -np {N}}"

# Job settings (Slurm or PBS). Empty values are left out of the job script.
WALLTIME="${WALLTIME:-48:00:00}"    # per job; a case that hits the limit restarts where it stopped
PARTITION="${PARTITION:-}"          # Slurm partition / PBS queue
ACCOUNT="${ACCOUNT:-}"              # Slurm account / PBS project
MEM_PER_CPU="${MEM_PER_CPU:-2G}"    # Slurm only
EXTRA_JOB_LINES="${EXTRA_JOB_LINES:-}"  # extra "#SBATCH ..." or "#PBS ..." lines, separated by ';'

# ---- extraction ------------------------------------------------------------
# Fields saved at every write time by extract.sh (all fields are saved at the last time).
EXTRACT_FIELDS="${EXTRACT_FIELDS:-alpha.water T cS sCrust Yv mDot U p_rgh}"
