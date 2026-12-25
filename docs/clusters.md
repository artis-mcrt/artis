# Runs on a cluster

Each simulation has its own {term}`model folder`. Keep the source code and the git metadata in a subfolder `artis` of
the model folder, not only the executables. The code then finds its data files in `artis/data`.

## Which version to use

Two branches of the repository are for users, and each release has a tag:

- `main` holds the newest code. The version [latest](https://artis-mcrt.readthedocs.io/en/latest/) of this site
  describes it.
- `release` is the branch for production runs. It holds the code of the newest release tag.
- Each release has a tag with its date, e.g. `v2026.11.9`. The version
  [stable](https://artis-mcrt.readthedocs.io/en/stable/) of this site describes the newest tag.

Use the branch `release` for a production run. Read the version `stable` of this site for that branch. For the
results of a paper, use one tag for all the model folders. A tag names one fixed commit, so each model folder gets the
same code, also after a later change of `release`. [Make the model folder](#make-the-model-folder) gives the
commands that select a tag.

The [releases page](https://github.com/artis-mcrt/artis/releases) on GitHub gives the changes of each release, and the
core hours of two production runs (see [Plan a simulation](planning.md#reference-costs)). Read the notes of each
release after your tag before you select a newer tag for a new simulation. The options and the keys of `input.toml`
can change between two versions.

The log of rank 0 of each job starts with the git version of the build. Record the version and the preset of each job
with the results:

```sh
grep -E 'git (version|status):|preset( edits)?:' job_from_ts*/output_0-0.txt
```

A version that ends with `-dirty`, or a `git status` line that names files, says that the clone had changes outside
the commits of git. The log lines with the label `uncommitted preset edits` give each changed line of the preset.

## Make the model folder

`scripts/new-model-folder.sh` of a clone makes the model folder. It clones the branch `release` into the subfolder
`artis` of the new folder, and it copies the template of the run-time parameters of that source. Make a first clone if
you have none:

```sh
git clone https://github.com/artis-mcrt/artis.git ~/artis
~/artis/scripts/new-model-folder.sh mymodel
cd mymodel
```

To use a tag, run these commands in the model folder before you change the run-time parameters. Replace `v2026.11.9`
with the tag that you select:

```sh
git -C artis checkout v2026.11.9
rm -f input.toml
cp artis/scripts/input-template.txt input.txt
```

The tags up to `v2026.11.9` read `input.txt`, which gives each value by the number of its line. The second command
removes the `input.toml` of the branch `release`. artistools otherwise reads that file and not the `input.txt` of the
simulation. The third command copies the template of the tag, because the run-time parameters can change between
versions.

A later tag reads `input.toml`. For such a tag, replace the last two commands with
`cp artis/scripts/input-template.toml input.toml`. The tags from `v2023.10` to `v2026.5.15` have no template. For such
a tag, copy `artis/tests/classicmode_1d_3dgrid_inputfiles/input-newrun.txt` to `input.txt` instead. That file is the
`input.txt` of a test of the tag, so its lines agree with the code of the tag. The tags before `v2023.10` have no
template and no such file of the test.

Next, go into the source folder:

```sh
cd artis
```

An HPC cluster gives the compiler and the MPI library through a module or a spack command. For the systems that we use,
the top of the Slurm script in `scripts/artis-*.sh` names the module specifications that work. For Open MPI, select the
compiler with `export OMPI_CXX=g++`. On Virgo, each job builds `sn3d` and `exspec`. If you only submit jobs, skip the
`make` below. To build in a login shell on Virgo, first do the steps of
[Build in a login shell on Virgo](#build-in-a-login-shell-on-virgo).

Next, symlink an options {term}`preset` to `artisoptions.h`:

```sh
ln -s artisoptions_classic.h artisoptions.h
```

[Option presets](presets.md) says what each {term}`preset` is for, and [Compile-time options](options.md) describes
every option. Set the number of packets of all {term}`ranks <rank>` together (`NUM_PACKETS`) for your rank count, e.g.
with `vim artisoptions.h`. The value of a preset is not always correct for a production run (see
[Option presets](presets.md#which-preset)).

Next, compile and go up a level to the model folder:

```sh
make
cd ..
```

Then make sure that the model folder holds a full set of input files: `model.txt`, `abundances.txt` (only for a
`model.txt` of format version 1), an atomic database (see [Atomic and model data](data.md)), and `input.toml`. A tag
up to `v2026.11.9` needs `input.txt` in place of `input.toml`. The file of the template holds the values of a test
model. Set these values for your model: the {term}`timesteps <timestep>`, the times, and the {term}`LTE` and grey
timesteps (see [Input files](inputfiles.md)).

## Submit the job

Export these variables in your `.bashrc`. Set only the variables that your cluster needs. These variables apply to each
`sbatch` command of your shell.

```sh
export EMAIL=your_email_address
export SBATCH_ACCOUNT=your_project_account
export SBATCH_PARTITION=your_partition
```

`EMAIL` gives the address for the messages of Slurm. `sbatch` reads `SBATCH_ACCOUNT` and `SBATCH_PARTITION` at each
submission. A job gets the environment of its submission by default (the option `--export=ALL` of `sbatch`), so the
job scripts submit the next job with the same values. These variables replace the `#SBATCH` lines of the job script,
and an option on the command line of `sbatch` replaces the variables (see the section "INPUT ENVIRONMENT VARIABLES" of
the [sbatch manual](https://slurm.schedmd.com/sbatch.html)). The variables also replace the `#SBATCH` lines of the
post-processing job. On Cosma8, that job uses the partition `cosma8-serial`, and `SBATCH_PARTITION` replaces it.

Then run `artis/scripts/submit.sh` in the model folder:

```sh
artis/scripts/submit.sh
```

The script finds the cluster from the host name. It knows these clusters:

- Cosma8;
- Kelvin2;
- Leonardo;
- Virgo.

The script gives `EMAIL` to `sbatch`. Each job script gives `EMAIL` to `sbatch` again when it submits the next job.
On Leonardo and Virgo, the script calls the submit script of the cluster, `artis/scripts/artis-<cluster>-submit.sh`,
because `sbatch` must get some options on the command line there:

- The Virgo submit script gives these values:
  - the rank count;
  - the memory;
  - the partition;
  - the wall time.

  `SBATCH_PARTITION` thus does not change the partition there.
- The Leonardo submit script gives only the job name and the email address. The other values come from the `#SBATCH`
  lines of `scripts/artis-leonardo-slurmjob.sh`.

The job script holds the other values, e.g. the rank count and the wall time. On Virgo, the submit script holds these
values. Each model folder has its own clone, so an edit of these scripts changes only the values of that model folder.
The `git status` line of the log then names the changed script.

A new simulation keeps the default Slurm output file, `slurm-<job ID>.out`, and a custom submission script such as
`submit.slurm`. Put a custom output file such as `job.out` outside the model folder.
See [which files a new simulation removes](outputfiles.md#a-new-simulation-removes-the-files-of-the-previous-one).

## What the job scripts do

The job scripts resubmit themselves until the simulation finishes. They then queue a post-processing job
(`scripts/exspec-zip-*.sh`) that merges and compresses the output files. A job that stops at a `timestep_finish` before
the last timestep of the model queues no job. A job that ends with a crash also queues no job.

The post-processing job runs `exspec` only if both `emission.out` and `emission.out.zst` are absent.
The job also installs [artistools](https://github.com/artis-mcrt/artistools) with uv.
It runs `artistools cache make .` to make Parquet caches of the packets, the {term}`estimators <estimator>`,
and other files.

## Port the job scripts to a new cluster

The scripts of `scripts/` hold the partitions and the compiler setup of four clusters. Three of them load modules, and
the scripts of Virgo use spack and pixi. For a different cluster, copy
`scripts/artis-cosma8.sh` to a new file, e.g. `scripts/artis-mycluster.sh`. Change these lines of the copy:

- the `#SBATCH` lines of these values, unless the variables of [Submit the job](#submit-the-job) set them:
  - the partition;
  - the account;
  - the rank count;
  - the wall time;
- the `module` lines;
- the two `sbatch` commands at the end. They name `artis/scripts/artis-cosma8.sh` and
  `artis/scripts/exspec-zip-cosma8.sh`, so a copy that keeps them submits the jobs of Cosma8.

A job script must do these steps:

1. Set the Slurm values, e.g. the rank count, the wall time, the partition, and the account.
2. Load a compiler and an MPI library, or export `OMPI_CXX`.
3. Go to the model folder. Slurm gives it in `SLURM_SUBMIT_DIR`.
4. Run `make sn3d exspec` in `artis`, so that `exspec` has the same source version as `sn3d`.
5. Get the hours that remain with `scripts/slurmjobhoursleft.py`, and give them to `sn3d -w`.
6. Stop if the status of `mpirun` is not zero, because that is a crash. `sn3d` gives zero when it writes
   `RESTART_NEEDED`.
7. Search `output_0-0.txt` for `RESTART_NEEDED`. If the text is there, submit the same job script again.
8. If that text is absent, search `output_0-0.txt` for `No need for restart`. `sn3d` writes it after the last timestep
   of the model. If the text is there, submit the post-processing job.

Copy `scripts/exspec-zip-cosma8.sh` for the post-processing job. Change its modules, and change its `#SBATCH` lines of
the partition, the account, and the memory. Add the host name of the
cluster to `scripts/submit.sh` if you use that script.

[Bundled scripts](scripts.md) lists every script, and [Post-processing with exspec](exspec.md) says what `exspec`
does.


## Build in a login shell on Virgo

`scripts/artis-virgo-slurmjob.sh` builds `sn3d` and `exspec` at the start of each job. The first job also installs
pixi and gcc 16.2 into `/lustre/theory/$USER/.pixi`. Do the steps of this section to build in a login shell, e.g. for a
compile test or for `tests/runtest.sh`.

The build takes g++ from a global environment of pixi and Open MPI from spack. The job scripts use the same folders,
so the jobs and your login shell use one installation of pixi.

1. Add these lines near the top of `~/.bashrc`. Put them above the test for an interactive shell (`case $- in`), if
   the file has one.

   ```sh
   export LUSTRE_HOME=/lustre/theory/$USER
   export PIXI_HOME="$LUSTRE_HOME/.pixi"
   export PIXI_CACHE_DIR="$LUSTRE_HOME/.cache/rattler"
   export PATH="$PATH:$PIXI_HOME/bin"
   ```

   The install script of pixi and each `pixi global` command read `PIXI_HOME`. Without it, pixi uses `$HOME/.pixi` on
   the home file system. The last line adds the folder of `pixi` at the end of the `PATH`, so `g++` and `c++` stay the
   compilers of Virgo. For a parallel build, also add the `MAKEFLAGS` line of
   [Parallel builds](installation.md#parallel-builds).

   Older copies of the job scripts add a `PATH` line for pixi at the end of `~/.bashrc`. That line puts the `g++` of
   pixi before the `g++` of Virgo. If the end of `~/.bashrc` has an `export PATH` line with `.pixi/bin`, remove that
   line.

   If your Lustre folder is different, also change `LUSTRE_HOME` in `artis/scripts/artis-virgo-slurmjob.sh` and
   `artis/scripts/exspec-zip-virgo-slurmjob.sh` of each model folder. By default, `scripts/new-model-folder.sh` gives
   each model folder its own clone.

2. Find your login file. At login, bash reads only the first of these files that exists: `~/.bash_profile`,
   `~/.bash_login`, and `~/.profile`. That file is the login file. If none of them exists, copy `/etc/skel/.profile` to
   `~/.profile`.

   Do not make a new `~/.bash_profile` next to an existing `~/.profile`. Bash then ignores `~/.profile`, e.g. its
   `PATH` lines for `~/bin` and `~/.local/bin`.

   Make sure that the login file sources `~/.bashrc`. The `~/.profile` of `/etc/skel` does this. If your login file
   does not source `~/.bashrc`, add these lines to it:

   ```sh
   if [ -f ~/.bashrc ]; then
       . ~/.bashrc
   fi
   ```

3. Log in again. Make sure that `echo "$PIXI_HOME"` shows a folder in `/lustre`. Then install pixi and gcc 16.2:

   ```sh
   curl -fsSL https://pixi.sh/install.sh | PIXI_NO_PATH_UPDATE=1 bash
   pixi global install "gxx==16.2"
   ```

   Without `PIXI_NO_PATH_UPDATE=1`, the install script adds a `PATH` line at the end of `~/.bashrc`. Step 1 already
   adds the folder of `pixi`. The job scripts also set `PIXI_NO_PATH_UPDATE=1` and install the same version of gcc.

4. Add these lines to the end of the login file:

   ```sh
   if command -v spack > /dev/null; then
       eval "$(spack load --first --sh openmpi%gcc)"
       export OMPI_CXX="$PIXI_HOME/envs/gxx/bin/g++"
       mpi_rpath=$(readelf -d "$(mpicxx --showme:libdirs)/libmpi.so" | awk -F'[][]' '/RPATH|RUNPATH/{print $2}')
       export LDFLAGS="-Wl,-rpath-link,$mpi_rpath -Wl,-rpath,$PIXI_HOME/envs/gxx/lib"
   fi
   ```

   The lines do these tasks:

   - The `if` test skips the lines on a host that has no `spack` command.
   - `spack load` puts the `mpicxx` of Open MPI on the `PATH`. Virgo gives Open MPI through spack, not through a
     module. A oneAPI build of Open MPI also exists, so `%gcc` selects the gcc build.
   - `OMPI_CXX` tells `mpicxx` to call the g++ of pixi.
   - `-rpath-link` gives the linker the folders of the libraries that `libmpi.so` needs. The linker of pixi is a cross
     linker, so it does not read the DT_RPATH of `libmpi.so`. Without this option, the link stops with undefined
     references from `libmpi.so`.
   - `-rpath` writes the library folder of the pixi environment into each program. `sn3d` then loads the `libstdc++`
     of gcc 16.2, which is newer than the copy of the system. The compute nodes must therefore mount that folder, and
     they mount Lustre.

   Keep these lines out of `~/.bashrc`. The `spack load` takes some seconds, and each shell that reads `~/.bashrc`
   then waits for it. The line of `mpi_rpath` also needs the `mpicxx` of the `spack load`.

   Export `LDFLAGS` in the environment. The Makefile appends to a value from the environment. A value on the command
   line of `make` replaces the flags that the Makefile adds, e.g. the zstd library and the `-ltbb` of `STDPAR=ON`.

   These lines change each login shell, not only the build of ARTIS:

   - `spack load` also puts the programs that Open MPI needs before `/usr/bin`, e.g. `python3`, `ssh`, and
     `pkg-config`. The `python3` of spack does not find the packages of `pip install --user`.
   - `mpicxx` calls the g++ of pixi for each code. That g++ does not search `/usr/include`, so it does not find all
     the headers of the system.
   - Each program that a build links with `LDFLAGS` takes a library from `$PIXI_HOME/envs/gxx/lib` if that folder
     holds it, e.g. `libz.so.1`.
   - On Virgo, each `ssh` command starts a login shell, so it also waits for the `spack load`.

   Before you build other code in a login shell, run `unset OMPI_CXX LDFLAGS`.

5. Log in again. Then check the result:

   ```sh
   mpicxx --version
   echo "$LDFLAGS"
   ```

   The first line of the output of `mpicxx` names conda-forge gcc 16.2.0. In `LDFLAGS`, a folder in `/cvmfs` must
   follow `-rpath-link,`. If no folder follows it, `mpicxx` was not on the `PATH` when the line ran.

6. Go back to the `artis` folder of the model folder. Then continue [Make the model folder](#make-the-model-folder)
   from the symlink of the preset. After the `cd ..` of that section, `ldd artis/sn3d` shows the `libstdc++.so.6` of
   `$PIXI_HOME/envs/gxx/lib`.

Next: [Analyse the results](analysis.md).
