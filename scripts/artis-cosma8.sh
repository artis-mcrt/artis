#!/bin/bash -l
#SBATCH --ntasks 960
##SBATCH --ntasks 1024
##SBATCH --ntasks 1920
##SBATCH --ntasks 3072
#SBATCH --time=70:00:00
#SBATCH --partition=cosma8-rome
##SBATCH --partition=cosma8-milan
#SBATCH --account=dp033
##SBATCH --account=dp385
#SBATCH --exclusive
#SBATCH --mail-type=ALL
##SBATCH --mail-user=f.callan@qub.ac.uk
##SBATCH --mail-user=luke.shingles@gmail.com

module purge
module load cosma
module load gnu_comp
# GSL is no longer used by artis, but is still loaded so that these scripts work with older versions too
module load gsl
module load openmpi
module load python

module list

cd "${SLURM_SUBMIT_DIR:?}" || exit 1

export MAKEFLAGS="--jobs=$(nproc)"
cd artis
# Build exspec together with sn3d, so that exspec reads the packet files with the same source version.
# The exspec job scripts can run exspec without a build.
make sn3d exspec || exit 1
cd ..

echo "CPU type: $(c++ -march=native -Q --help=target | grep -- '-march=  ' | cut -f3)"

hoursleft=$(python3 ./artis/scripts/slurmjobhoursleft.py ${SLURM_JOB_ID})
if [ -z "$hoursleft" ]; then
    echo "[warning] The remaining wall time is unknown, so sn3d runs without -w. Slurm can then stop the job at its time limit, and no next job starts."
fi
# A lock of a job that Slurm stopped, e.g. at its time limit, must not stop this job.
./artis/scripts/remove-old-model-folder-lock.sh
source ./artis/scripts/corehours-before.sh
echo "$(date): before srun sn3d. hours left: $hoursleft"
time mpirun -- ./artis/sn3d ${hoursleft:+-w "$hoursleft"}
mpirun_status=$?
hoursleftafter=$(python3 ./artis/scripts/slurmjobhoursleft.py ${SLURM_JOB_ID})
echo "$(date): after srun sn3d finished. hours left: $hoursleftafter"
source ./artis/scripts/corehours-after.sh

# sn3d gives 0 also when it writes RESTART_NEEDED, so a non-zero status is a crash.
if [ $mpirun_status -ne 0 ]; then
    echo "$(date): mpirun sn3d gave status $mpirun_status, so this job submits nothing"
    exit $mpirun_status
fi

if grep -qs "RESTART_NEEDED" output_0-0.txt; then
    sbatch -J "${PWD##*/}" ${EMAIL:+--mail-user="$EMAIL"} -- artis/scripts/artis-cosma8.sh
elif grep -qs "No need for restart" output_0-0.txt; then
    # sn3d writes this text after the last timestep of the model. The post-processing job has no effect before that.
    sbatch -J "exspec_${PWD##*/}" ${EMAIL:+--mail-user="$EMAIL"} -- artis/scripts/exspec-zip-cosma8.sh
fi
