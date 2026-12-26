#!/usr/bin/env bash

if [ $# -gt 0 ]; then
  echo "Usage: artis/scripts/remove-old-model-folder-lock.sh with no argument, in the model folder of a Slurm job. The script removes artis.pid if the job that made it has ended." >&2
  exit 1
fi

# line 4 of artis.pid is the Slurm job ID. Outside Slurm, sn3d and exspec test the process of the lock themselves.
lock_jobid=$(sed -n 4p artis.pid 2>/dev/null)
if [ -z "$SLURM_JOB_ID" ] || [[ ! $lock_jobid =~ ^[0-9]+$ ]]; then
  exit 0
fi

# After a requeue, the job keeps its ID, so the lock is from the stopped run of this job.
if [ "$lock_jobid" != "$SLURM_JOB_ID" ]; then
  # Slurm can hide the jobs of other users. The list must thus have this job, and this user must own the lock.
  current_jobids=$(squeue --noheader --user="$(id -un)" --format=%A) || current_jobids=
  if [ ! -O artis.pid ] || ! grep -qx "$SLURM_JOB_ID" <<< "$current_jobids"; then
    echo "[warning] It is unknown if the Slurm job $lock_jobid of artis.pid has ended, so the lock stays."
    exit 0
  fi
  if grep -qx "$lock_jobid" <<< "$current_jobids"; then
    echo "[warning] The Slurm job $lock_jobid of artis.pid has not ended, so the lock stays."
    exit 0
  fi
fi

echo "The lock artis.pid is from a stopped run of the Slurm job $lock_jobid, so the script removes it."
rm -f artis.pid
