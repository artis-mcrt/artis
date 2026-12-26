#!/bin/bash
## The #SBATCH directives do not work in the CentOS virtual application environment.
## artis-virgo-submit.sh therefore gives them to sbatch as command-line options.

export APPTAINER_CONTAINER="/cvmfs/vae.gsi.de/vae26/slurm-25-11/container/user_container-develop.sif"
export APPTAINER_NAME="vae26-user_container"
export APPTAINER_SHARENS=true
export APPTAINER_CONFIGDIR=/tmp/$USER

export LUSTRE_HOME="/lustre/theory/$USER"
export PIXI_HOME="$LUSTRE_HOME/.pixi"
export PIXI_BIN_DIR="$PIXI_HOME/bin"
export PIXI_CACHE_DIR="$LUSTRE_HOME/.cache/rattler"
export UV_INSTALL_DIR="$LUSTRE_HOME/.local/bin"
export UV_CACHE_DIR="$LUSTRE_HOME/.cache/uv"
export UV_PYTHON_INSTALL_DIR="$LUSTRE_HOME/.local/share/uv/python"
export UV_PYTHON_BIN_DIR="$LUSTRE_HOME/.local/bin"
export UV_TOOL_DIR="$LUSTRE_HOME/.local/share/uv/tools"
export UV_TOOL_BIN_DIR="$LUSTRE_HOME/.local/bin"
export PATH="$PIXI_BIN_DIR:$UV_INSTALL_DIR:$UV_TOOL_BIN_DIR:$PATH"

if [ ! -x "$PIXI_BIN_DIR/pixi" ]; then
    curl -fsSL https://pixi.sh/install.sh | PIXI_NO_PATH_UPDATE=1 bash
fi

if [ ! -x "$PIXI_HOME/envs/gxx/bin/g++" ]; then
    "$PIXI_BIN_DIR/pixi" global install "gxx==16.2"
fi

eval `spack load --first --sh openmpi%gcc`
# ARTIS no longer uses GSL. An older version needs both of these lines.
#eval `spack load --first --sh gsl%gcc`
#export LD_LIBRARY_PATH=$(gsl-config --prefix)/lib/:$LD_LIBRARY_PATH

export MAKEFLAGS="--jobs=$(nproc)"
export OMPI_CXX="$PIXI_HOME/envs/gxx/bin/g++"

# The conda linker of pixi ignores the DT_RPATH of libmpi.so. The option -rpath
# finds the libstdc++ of pixi at run time.
mpi_rpath=$(readelf -d "$(mpicxx --showme:libdirs)/libmpi.so" | awk -F'[][]' '/RPATH|RUNPATH/{print $2}')
export LDFLAGS="-Wl,-rpath-link,$mpi_rpath -Wl,-rpath,$PIXI_HOME/envs/gxx/lib"

cd "${SLURM_SUBMIT_DIR:?}" || exit 1

cd artis
# Build exspec together with sn3d, so that exspec reads the packet files with the same source version.
# The exspec job scripts can run exspec without a build.
make sn3d exspec || exit 1
cd ..

echo "CPU type: $("$OMPI_CXX" -march=native -Q --help=target | grep -- '-march=  ' | cut -f3)"

hoursleft=$(python3 ./artis/scripts/slurmjobhoursleft.py ${SLURM_JOB_ID})
if [ -z "$hoursleft" ]; then
    echo "[warning] The remaining wall time is unknown, so sn3d runs without -w. Slurm can then stop the job at its time limit, and no next job starts."
fi
# A lock of a job that Slurm stopped, e.g. at its time limit, must not stop this job.
./artis/scripts/remove-old-model-folder-lock.sh
source ./artis/scripts/corehours-before.sh
echo "$(date): before srun sn3d. hours left: $hoursleft"

time srun -- ./artis/sn3d ${hoursleft:+-w "$hoursleft"}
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
    source ./artis/scripts/artis-virgo-submit.sh
elif grep -qs "No need for restart" output_0-0.txt; then
    # sn3d writes this text after the last timestep of the model. The post-processing job has no effect before that.
    source ./artis/scripts/exspec-zip-virgo-submit.sh
fi
