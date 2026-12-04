#!/usr/bin/env python3
# /// script
# requires-python = ">=3.6"
# ///
"""Print the hours that remain before the time limit of a Slurm job."""

import argparse
import datetime as dt
import re
import subprocess
import sys


def get_hours_left(strendtime: str, now: dt.datetime) -> float:
    """Give the hours from now to the end time that squeue prints. now must be an aware local time."""
    # squeue prints a local time without a timezone. In the repeated hour of a daylight-saving change, such a time has
    # two meanings. The job still runs, so its end is the first meaning after now
    endtime_naive = dt.datetime.strptime(strendtime, "%Y-%m-%dT%H:%M:%S")  # ruff: ignore[call-datetime-strptime-without-zone]
    endtimes = sorted({endtime_naive.replace(fold=fold).astimezone() for fold in (0, 1)})
    endtime = next((endtime for endtime in endtimes if endtime > now), endtimes[-1])
    return (endtime - now).total_seconds() / 3600


def main() -> None:
    """Print the hours between now and the end time that squeue gives for the job."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("jobid", help="the ID of the Slurm job, e.g. $SLURM_JOB_ID")
    jobid = parser.parse_args().jobid
    # squeue gives an array task the job ID <jobid>_<taskid>
    if not re.fullmatch(r"[0-9]+(_[0-9]+)?", jobid):
        parser.error(f"the job ID {jobid!r} is not of the form <jobid> or <jobid>_<taskid>")
    # the time format of the user, e.g. SLURM_TIME_FORMAT=relative, gives an end time that strptime() cannot read
    cmd = ["env", "SLURM_TIME_FORMAT=standard", "squeue", "-j", jobid, "--noheader", "--Format", "EndTime"]
    try:
        cmdendtime = subprocess.run(  # ruff: ignore[replace-stdout-stderr]
            cmd,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            check=True,
            universal_newlines=True,  # ruff: ignore[replace-universal-newlines]
        )
        print(get_hours_left(cmdendtime.stdout.strip(), dt.datetime.now().astimezone()))
    except (subprocess.CalledProcessError, ValueError) as err:
        # the job script then runs sn3d without a wall time limit
        sys.exit(f"slurmjobhoursleft.py: squeue gave no end time for job {jobid}: {err}")


if __name__ == "__main__":
    main()
