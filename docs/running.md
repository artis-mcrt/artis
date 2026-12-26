# Running sn3d

Run `sn3d` in the {term}`model folder`. A local run with eight MPI {term}`ranks <rank>` looks like this:

```sh
mpirun -np 8 artis/sn3d &
tail -F output_0-0.txt
```

`tail -F` waits until `sn3d` makes the log file. Press Ctrl+C to stop following it.

Run `artis/sn3d -h` to list all command-line options. `artis/sn3d --version` gives the git version, the preset, and
the compiler of the build. An unknown option or argument stops `sn3d` before it reads a file.

## The model folder lock

Only one job can use the model folder at a time. Rank 0 of `sn3d` or `exspec` makes the file `artis.pid` before the job
changes a file, and removes it at the end of the job. If the file exists, a new job stops. The input check `sn3d -c`
needs no lock, so you can run it at any time.

After a crash, a `scancel`, or a stop at the time limit of Slurm, `artis.pid` stays in the model folder. The next job
replaces the file in these cases:

- The process of the file ran on the same host and has ended.
- The file is from a Slurm job, and that job has ended. Each job script of `scripts/` tests this with
  `remove-old-model-folder-lock.sh` before it starts `sn3d` or `exspec`.

In all other cases, the message of the new job names the process, the host, and the Slurm job of the file. Make sure
that this job does not run. Then remove `artis.pid`.

## The logs

`sn3d` writes one line with the name of the {term}`job folder` to the standard output, and then nothing more unless a
crash occurs. Each MPI rank n writes a log file `output_n-t.txt` into the job folder, where t is the thread of that rank
(see [Output files](outputfiles.md)). A run without threads writes only the files of thread 0. `sn3d` keeps a symlink
`output_0-0.txt` in the model folder that points to the log of rank 0 and thread 0.

The log of rank 0 starts with these lines:

- the git version;
- the {term}`preset` that the symlink `artisoptions.h` points to;
- the uncommitted edits of the preset;
- the compiler and the compile flags;
- the MPI library;
- the options of `artisoptions.h`.

The log lines with the label `uncommitted preset edits` compare the preset with its committed version. The committed
version is the version of the preset in the git commit of the build. The text after the label has one of these forms:

- `-` and a line of the committed version;
- `+` and a line of the preset that the build used;
- `none` if the build used the committed version;
- `unknown` and the reason, e.g. that the source folder is not a git checkout.

A first line names the committed preset of the comparison if it is not the file of the `preset:` line, e.g. for a chain
of symlinks. If git does not track the file that `artisoptions.h` points to, the symlink `artisoptions_base.h` in the
same folder can name the committed preset that the file came from. The setup scripts of the tests in `tests/` make this
symlink.

Record the git version, the preset, and these lines with the results.

After each {term}`timestep`, the log gives the progress of the model and an estimate of the
time for the remaining requested timesteps. The estimate uses the duration of the last timestep. The same line gives
the number of warnings in the logs of all ranks since the start of the job, and the end of the log gives the total.
Each rank writes the warnings of its own cells, so most warnings are in the logs of the other ranks and not in the log
of rank 0.

## Check the input before a job

Run `sn3d` with the option `-c` before you submit a job. The check reads the input files as a run does, and it stops
before the first timestep:

```sh
mpirun -np 4 artis/sn3d -c
```

An error in an input file then stops the check, and not a job that waited in the queue. When the check finds no
error, `sn3d` writes these lines to the standard output:

- the counts of the model and of its atomic data:
  - the model cells with matter and a propagation cell;
  - the elements of `compositiondata.txt`;
  - the ions, the levels, and the lines of their atomic data;
  - the excited NLTE levels and the superlevels;
- the elements of the model that have no ion in `compositiondata.txt`, with the mass of each element in solar masses;
- a maximum of five cells with the largest sums of the mass fractions of these elements. If each element with mass
  in the model has an ion, one line says so in place of these two lines;
- the range of the arrival times at the observer that have the light of all the ejecta;
- the largest peak memory of one rank in the check. For a new simulation, the line also gives the memory of one
  packet. Each rank of a run needs that memory for each of its packets;
- `input check: complete`.

The peak memory includes the arrays that the ranks of a node share, so it changes with the rank count of the check.

`sn3d` has no lines, no continua, and no cooling processes for an element with no ion. A cell that holds mostly such
elements can get a temperature at a limit, as two cells of
[Example: a nebular spectrum](example.md#8-check-the-results) do. The log of rank 0 of each run also has the two lines
of these elements. The two lines use the composition at the time of the model. They do not show an element that only
a radioactive decay makes at a later time, e.g. Fe from the decay of Ni56 and Co56.

The range of the arrival times is for a run that stops at the stop timestep of `input.txt`. It uses the same rule as
the row `arrival times` of `artistools check` (see [Plan a simulation](planning.md#the-time-range)). To examine a
spectrum that you plan, give its time in days with the option `-t`. You can give the option more than one time:

```sh
mpirun -np 4 artis/sn3d -c -t 220 -t 240
```

`sn3d` reports whether the entire timestep of each spectrum lies within the range of arrival times.
The [nebular example](example.md#4-select-the-options) uses the spherical grid of the input model.
For a run from 170 to 250 days, the check gives these lines.

```text
input check: the arrival times from 177.04 to 239.65 days have the light of all the ejecta, for a run that stops before timestep 50 at 250.00 days.
input check: the spectrum at 220 days is the spectrum of timestep 33, from 219.28 to 220.97 days. It has the light of all the ejecta.
input check: the spectrum at 240 days is the spectrum of timestep 44, from 238.69 to 240.54 days. It does not have the light of all the ejecta. For this spectrum, the run must stop at 250.93 days or later.
```

Read the line for each spectrum. The check can finish with `input check: complete` even if a spectrum lacks light
from part of the ejecta. The suggested start and stop times are approximate. A change to `tmin_days` or `tmax_days`
moves the edges of the timesteps. Repeat the check after each change.

The check works in the folder `inputcheck` of the model folder, and it changes no other file of the model folder. The
folder holds the log of each rank, e.g. `inputcheck/output_0-0.txt`, with the `mem_usage` lines for the memory of the
arrays. It also holds the files that a simulation writes before its first timestep, e.g. `timesteps.out`. Each check
removes the folder of the check before it, so run only one check at a time in a model folder. A new simulation and
`scripts/clean.sh` remove the folder too.

A check differs from a run in these points:

- When a run would restore `input.txt` from `input-newrun.txt`, the check reads `input-newrun.txt` directly.
  See the [order of the parameter files](inputfiles.md#inputtxt).
- The check of a new simulation needs little memory for the packets, so a low rank count is sufficient, e.g. on a
  login node.
- The check of a resumed simulation needs the rank count and the memory of the simulation, because each rank reads
  its own {term}`restart files <restart file>`.

## A simulation in several jobs

To split a simulation across jobs, give `sn3d -w` the available wall time in hours.
The [cluster scripts](clusters.md#what-the-job-scripts-do) get this value from Slurm.
`sn3d` always starts the first timestep of a job. From the second timestep, it saves the grid and the packets
before it tests the remaining wall time.

### When sn3d writes the restart files

`sn3d` writes the {term}`restart files <restart file>` and updates `input.txt` after the grid update of each timestep,
except the first timestep of a job. It removes the restart files of the timestep before only after each rank writes
its new files. `input.txt` thus always names the timestep of the newest complete set of restart files, also after a
crash. A job of one timestep writes no restart files.

### The remaining wall time

`sn3d` measures the time from the start of the previous packet propagation until it saves the current restart files.
This interval includes the grid update. To continue, `sn3d` needs at least 1.5 times this interval plus 120 seconds.
For the last requested timestep, it increases the allowance from 120 to 900 seconds for the additional output files.
The log lines with `TIMED_RESTARTS` show the decision.

### The next step after a job

Read the log of rank 0 to decide what to do next.

| Text in the log | Next step |
| --- | --- |
| `RESTART_NEEDED` | The job has too little time for the next timestep. The cluster script submits the next job. For a manual run, use the current `input.txt` and the same rank count. |
| `Completed the requested timestep range` | The job reached `timestep_finish` before the end of the model. To continue, increase only `timestep_finish` in `input.txt`. Then submit the next job. |
| `No need for restart` | The job reached the end of the model. The spectra and light curves are ready for [analysis](analysis.md). |

For example, a new job with the range `000 009` propagates timesteps 0 to 8.
Its last restart files hold the state before packet propagation at timestep 8.
To continue a 20-timestep model, change `008 009` to `008 020` in the current `input.txt`.
Keep the continuation flag at 1. The next job propagates timestep 8 again.

## Check a run

Examine these points during and after a run:

- the progress line after each timestep, with its estimate of the remaining time (see
  [Example: a nebular spectrum](example.md#7-follow-the-run));
- the `mem_usage` lines, against the memory of a node (see
  [Plan a simulation](planning.md#measure-the-cost-of-your-run));
- the warnings of the logs. Most runs give some of them, and some need a change of the input (see
  [Troubleshooting](troubleshooting.md#warnings-that-most-runs-give));
- the electron temperature T_e of the cells after the first timesteps. It must be between `MINTEMP` and `MAXTEMP`, and
  stable at the times of the results that you use (see [Plan a simulation](planning.md#the-first-timesteps) and
  [Example: a nebular spectrum](example.md#8-check-the-results));
- the rows of `artistools check` (see [Analyse the results](analysis.md#start-with-the-checks));
- the packet noise of the spectra (see [Analyse the results](analysis.md#is-the-packet-count-sufficient)).

The log of a complete job ends with the line `sn3d finished (job: ...)`. A job without that line had a crash or a kill
(see [Troubleshooting](troubleshooting.md#a-job-stopped-with-a-crash-or-a-memory-kill)).

## The ranks and the threads

Each MPI rank holds its share of `NUM_PACKETS` in memory and updates its own range of cells (see
[Plan a simulation](planning.md#the-ranks)).

A build with `OPENMP=ON` or with `STDPAR=ON` can add threads inside each rank, and `STDPAR=ON GPU=ON` runs the loops on
a GPU. [Make options](makeoptions.md) says which compiler gives threads with each option. A multithreaded run gives no
reproducible results.
