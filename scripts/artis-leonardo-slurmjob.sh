#!/bin/bash -l
#SBATCH --time=24:00:00
##default is 19 * 112 = 2128 cores
#SBATCH --nodes=19
#SBATCH --ntasks-per-node=112
#SBATCH --exclusive
#SBATCH --cpus-per-task=1
#SBATCH --partition=dcgp_usr_prod
#SBATCH --qos=dcgp_qos_bprod
##for nodes < 17, ntasks >1904 use qos normal:
##SBATCH --qos=normal
#SBATCH --account=EUHPC_R07_209
#SBATCH --mail-type=ALL

projectfolder="/leonardo_work/EUHPC_R07_209"

export PATH="$projectfolder/bin:$PATH"
export PIXI_HOME="$projectfolder/.pixi"
export PIXI_BIN_DIR="$projectfolder/.pixi/bin"
export PIXI_CACHE_DIR="$projectfolder/.cache/rattler"
export UV_CACHE_DIR="$projectfolder/.cache/uv"
export UV_PYTHON_INSTALL_DIR="$projectfolder/.local/share/uv/python"
export UV_PYTHON_BIN_DIR="$projectfolder/.local/bin"
export UV_TOOL_DIR="$projectfolder/.local/share/uv/tools"
export UV_TOOL_BIN_DIR="$projectfolder/.local/bin"
export PATH="$PIXI_BIN_DIR:$UV_TOOL_BIN_DIR:$PATH"

# Load the Open MPI of the system. It has the UCX transport of the InfiniBand
# network. A conda-forge Open MPI has no UCX. It falls back to TCP and the run
# then stops with "received unexpected process identifier". The module also
# gives zstd for the compressed files. Load the module after the exports
# above, because the module must put its own mpicxx first in the PATH.
module load openmpi/4.1.6--gcc--12.2.0-cuda-12.2
module list

# The Open MPI of the system is a build of gcc 12.2.0, which is too old for
# ARTIS. Compile the C++ with the conda-forge gcc instead. The MPI library has
# a C interface, so the two compilers are compatible.
export OMPI_CXX=g++

# libmpi.so of the system needs the libevent and the hwloc of /usr/lib64. The
# linker of conda-forge does not search that folder, so name it here.
export LDFLAGS="-Wl,-rpath-link,/usr/lib64"

cd "${SLURM_SUBMIT_DIR:?}" || exit 1

export MAKEFLAGS="--jobs=$(nproc)"
cd artis
# Build exspec together with sn3d, so that exspec reads the packet files with the same source version.
# The exspec job scripts can run exspec without a build.
make sn3d exspec || exit 1
cd ..

mpicxx --version
echo "CPU type: $(c++ -march=native -Q --help=target | grep -- '-march=  ' | cut -f3)"

hoursleft=$(python3 ./artis/scripts/slurmjobhoursleft.py ${SLURM_JOB_ID})
if [ -z "$hoursleft" ]; then
    echo "[warning] The remaining wall time is unknown, so sn3d runs without -w. Slurm can then stop the job at its time limit, and no next job starts."
fi
# A lock of a job that Slurm stopped, e.g. at its time limit, must not stop this job.
./artis/scripts/remove-old-model-folder-lock.sh
source ./artis/scripts/corehours-before.sh
echo "$(date): before srun sn3d. hours left: $hoursleft"
time srun --hint=nomultithread -- ./artis/sn3d ${hoursleft:+-w "$hoursleft"}
srun_status=$?

hoursleftafter=$(python3 ./artis/scripts/slurmjobhoursleft.py ${SLURM_JOB_ID})
echo "$(date): after srun sn3d finished. hours left: $hoursleftafter"
source ./artis/scripts/corehours-after.sh

# sn3d gives 0 also when it writes RESTART_NEEDED, so a non-zero status is a crash.
if [ $srun_status -ne 0 ]; then
    echo "$(date): srun sn3d gave status $srun_status, so this job submits nothing"
    exit $srun_status
fi

if grep -qs "RESTART_NEEDED" output_0-0.txt; then
    # the submit script sets the job name and the address of the next job
    source ./artis/scripts/artis-leonardo-submit.sh
elif grep -qs "No need for restart" output_0-0.txt; then
    # sn3d writes this text after the last timestep of the model. The post-processing job has no effect before that.
    source ./artis/scripts/exspec-zip-leonardo-submit.sh
fi
