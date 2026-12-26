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
  job_ids_and_states=$(squeue --noheader --user="$(id -un)" --states=all --format="%A %T") || job_ids_and_states=
  if [ ! -O artis.pid ] || ! grep -q "^$SLURM_JOB_ID " <<< "$job_ids_and_states"; then
    echo "[warning] It is unknown if the Slurm job $lock_jobid of artis.pid has ended, so the lock stays."
    exit 0
  fi
  # A job in any other state can have active processes or can continue later. Slurm forgets a job some time after its end.
  end_states="BOOT_FAIL|CANCELLED|COMPLETED|DEADLINE|FAILED|NODE_FAIL|OUT_OF_MEMORY|PREEMPTED|TIMEOUT"
  if grep "^$lock_jobid " <<< "$job_ids_and_states" | grep -qvE " ($end_states)$"; then
    echo "[warning] The Slurm job $lock_jobid of artis.pid has not ended, so the lock stays."
    exit 0
  fi
fi

# Only the job that makes this folder can remove an old lock (see claim_model_folder() in sn3d.h). A different job
# can replace the lock during the test above, so read the job ID again.
if ! mkdir artis.pid.removal; then
  echo "[warning] Another job removes an old lock now, so this script removes nothing. If no other job runs, remove the folder artis.pid.removal."
  exit 0
fi
if [ "$(sed -n 4p artis.pid 2>/dev/null)" = "$lock_jobid" ]; then
  echo "The lock artis.pid is from a stopped run of the Slurm job $lock_jobid, so the script removes it."
  rm -f artis.pid
fi
rmdir artis.pid.removal
