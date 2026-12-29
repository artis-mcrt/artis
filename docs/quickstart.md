# Quickstart

This page gives a first simulation, a check of the results, and a plot. Everything here runs on a laptop. The test model
takes a few minutes on four cores.

## 1. Install a compiler and MPI

On macOS:

```sh
brew install llvm open-mpi pkgconf zstd coreutils python
export PATH="$(brew --prefix llvm)/bin:$(brew --prefix coreutils)/libexec/gnubin:$PATH"
```

On Debian, and on Ubuntu 24.04 or a later version:

```sh
sudo apt-get install g++-14 openmpi-bin libopenmpi-dev libzstd-dev zstd git make curl xz-utils rsync python3 perl
export OMPI_CXX=g++-14
```

On Fedora 40 or a later version:

```sh
sudo dnf install gcc-c++ openmpi-devel libzstd-devel zstd git make curl xz rsync python3 perl
module load mpi/openmpi-$(uname -m)
```

On a different Linux system, get the same packages from your package manager or from a module.
Check that `python3 --version` gives Python 3.11 or later. The [test script](testing.md#the-end-to-end-tests)
needs this version in its `exspec` step. [Installation](installation.md) lists the other requirements.

## 2. Clone the repository

```sh
git clone https://github.com/artis-mcrt/artis.git
cd artis
```

## 3. Run a test model

The test replaces the folder `tests/kilonova_1d_testrun` each time it runs. Keep your own models in separate folders.

```sh
tests/runtest.sh kilonova_1d
```

This is the quickest complete simulation of the repository. The script downloads the atomic data of the test (about
15 MB) and builds `sn3d` and `exspec`. The first job runs timesteps 0 to 8. The second job resumes at timestep 8
and runs through timestep 19. The script checks the output files after the first job and again after `exspec`.

A different compiler or CPU type can give different checksums. The script then runs the other steps, and at the end it
lists the files that differ and exits with an error status. The output files are complete, so the next section still
works. [Testing](testing.md) describes the steps and how you run one step by name.

`tests/runtest.sh --list` lists the other test models.

## 4. Look at the results

The model folder `tests/kilonova_1d_testrun` now holds the output files, e.g. `light_curve.out.zst` and `spec.out.zst`.
[Output files](outputfiles.md) describes each one.

[artistools](https://github.com/artis-mcrt/artistools) plots and analyses them. It needs
[uv](https://docs.astral.sh/uv/), which section 1 does not install:

```sh
brew install uv                                  # macOS
curl -LsSf https://astral.sh/uv/install.sh | sh  # Linux
```

The Linux installer adds `uv` to the profile of your shell, but the current shell needs it too:

```sh
source "$HOME/.local/bin/env"  # Linux
```

Then install artistools:

```sh
uv tool install artistools
export PATH="$(uv tool dir --bin):$PATH"
```

The export gives the tool folder of `uv` to the current shell, and `uv tool update-shell` adds it to the profile of
your shell.

The commands of this site need artistools 2026.12.16 or a later version. `artistools --version` gives your version,
and `uv tool upgrade artistools` installs the newest release.

First, examine the model. Look for 25 spherical shells and an outer velocity of about 143151 km/s.

```sh
artistools inputmodel describe tests/kilonova_1d_testrun
artistools timesteps tests/kilonova_1d_testrun
```

Then check the results.

```sh
artistools check tests/kilonova_1d_testrun
```

`artistools check` can give warnings about the temperature limits and the energy. A warning gives an exit status of 1
even when the checksums agree. The checksums test whether the run reproduced the reference files.
The [checks of the results](analysis.md#start-with-the-checks) help you assess the physical results.

Look for 20 complete timesteps. The row `arrival times` gives the range from 0.59 to 5.23 days for the two jobs
together. The first job stops at 1.70 days. Its range of arrival times ends at 0.89 days, too early for the spectrum
at one day.

:::{warning}
The light curve and the spectrum of this test do not represent a real object or a realistic simulation of one. The
test shows only that the code runs correctly. It has few packets, and its atomic data has levels for only iron,
cobalt, and nickel. Do not compare these plots with observations or with published models.
:::

Plot the light curve and the spectrum at one day.

```sh
artistools plotlightcurves tests/kilonova_1d_testrun
artistools plotspectra -t 1 tests/kilonova_1d_testrun
```

:::{figure} images/lightcurve.png
:alt: The luminosity has a peak near 0.83 days and then decreases.

The bolometric light curve of the test, which does not represent a real object. Each of the 14 points gives the
luminosity at a timestep midpoint.
:::

:::{figure} images/spectrum.png
:alt: The spectrum at one day has its highest peak near 3470 Angstroms.

The spectrum of the test at one day, which does not represent a real object. The vertical axis gives the flux per unit
wavelength at a distance of one megaparsec.
:::

`plotspectra -t 1` selects timestep 5, from 0.89 to 1.05 days. The entire timestep must fit in the
[range of arrival times](planning.md#the-time-range).

## 5. Make your own model folder

Each simulation has its own model folder. Keep the source code in a subfolder `artis` of it. The code then finds its
physics data in `artis/data`. The commands below make a model folder from the input files of the test model. Run the
first command in the clone of step 2:

```sh
scripts/new-model-folder.sh --symlink ~/mymodel
cd ~/mymodel
tar -xf artis/tests/atomicdata_feconi.tar.xz
rsync -a --exclude 'results_md5_*' --exclude 'input-resume.txt' artis/tests/kilonova_1d_inputfiles/ ./
cp input-newrun.txt input.txt
```

The script makes the folder, a symlink `artis` to the clone, and an `input.txt` from `scripts/input-template.txt`.
The last command replaces that `input.txt` with the parameters for a new simulation.
The `input.txt` in `tests/kilonova_1d_testrun` refers to restart files that the test removes before it runs `exspec`.

For a production run, clone the branch `release` into the model folder in place of the symlink (see
[Which version to use](clusters.md#which-version-to-use)).

The test uses a small [atomic database](data.md#the-atomic-database) with levels for only iron, cobalt, and nickel.
Use a larger database for a production run.

Select the kilonova preset from the model folder.

```sh
ln -s artisoptions_kilonova_lte.h artis/artisoptions.h
```

[Option presets](presets.md) says what each {term}`preset` is for.

:::{note}
`artisoptions.h` is a symlink, so an edit changes the preset file of the clone, and each model folder that shares the
clone gets the same options. Give a model folder its own clone when it needs its own options.
:::

The preset has a value of `NUM_PACKETS` for about 1000 MPI {term}`ranks <rank>`. A laptop needs a much smaller value.
Change it in `artis/artisoptions.h`:

```c++
constexpr std::int64_t NUM_PACKETS = 1e6;
```

Also set the range of the {term}`timesteps <timestep>` in `input.txt`. The line with the comment `#  2: timestep_start
timestep_finish` holds the first timestep of the job and the stop timestep. The job stops before `timestep_finish`.
Change the line to run all 20 timesteps in one job.

```text
000 020                  #  2: timestep_start timestep_finish: ...
```

Build the code with the new packet count. Check the input and the spectrum time before you start the simulation.

```sh
make -C artis
mpirun -np 4 artis/sn3d -c -t 1
```

Check that the line for the spectrum at one day says `It has the light of all the ejecta.`
Then start the simulation.

```sh
mpirun -np 4 artis/sn3d &
tail -F output_0-0.txt
```

`output_0-0.txt` is the log of rank 0, and `tail -F` waits until `sn3d` makes it. Press Ctrl+C to stop following the
log file. [Running sn3d](running.md) describes the command-line options, the logs, and the restart of a long run.

## Next steps

These pages follow the Quickstart, in this order:

1. [Example: a nebular spectrum](example.md): a complete {term}`NLTE` run of a small model, with the checks and a
   spectrum.
2. [Example: the directions of a 3D model](directions.md): the direction bins, the virtual packets, and the
   polarisation of a small 3D model.
3. [Make your own model](ownmodel.md): the model files of a new model with artistools, and a first run of it.
4. [Plan a simulation](planning.md): the values that set the cost, the memory, and the noise of a run.
5. [Runs on a cluster](clusters.md): the version for a production run, and the Slurm job scripts.
6. [Analyse the results](analysis.md): the artistools command for each task.

[Option presets](presets.md), [Compile-time options](options.md), and [Input files](inputfiles.md) give the options
and the formats.

Next: [Example: a nebular spectrum](example.md).
