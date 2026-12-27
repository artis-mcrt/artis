# Example: the directions of a 3D model

This page takes a small 3D model through a run with {term}`virtual packets <virtual packet>` and polarisation. It
then reads the results for each direction in three ways:

- the spectra and the light curves of the {term}`direction bins <direction bin>`;
- the virtual packet spectra of the observer directions of `vpkt.txt`;
- the polarisation of these spectra.

Do the [Quickstart](quickstart.md) first, because it installs the compiler, the Message Passing Interface (MPI)
library, and artistools. [Example: a nebular spectrum](example.md) describes the model folder, the options, and the
checks of a run with more detail.

:::{note}
The example uses the model of the `classicmode_3d` test and the atomic data archive of the classic tests, so that every
step runs on a laptop. The model is a Type Ia supernova on a grid of only 10 cells for each coordinate. The simulation
of this page used 2.5 core hours on an Intel Xeon processor, which was 37 minutes with four {term}`ranks <rank>`.
Section 9 says what a production run changes.
:::

## 1. Make the model folder

Run these commands in the clone of the Quickstart. The script makes the {term}`model folder` and clones the branch
`release` into its subfolder `artis`. The `git` command then checks out the commit of the Quickstart clone in place of
`release`:

```sh
scripts/new-model-folder.sh ~/classic3d
git -C ~/classic3d/artis checkout --detach "$(git rev-parse HEAD)"
cd ~/classic3d
```

Copy the input files of the test into the model folder. Then download the atomic data of the test and unpack it:

```sh
rsync -a --exclude 'results_md5_*' --exclude 'input-resume.txt' --exclude 'compositiondata.txt' artis/tests/classicmode_3d_inputfiles/ ./
curl -fLO "https://github.com/artis-mcrt/artis/releases/download/$(cat artis/tests/atomic_data_release.txt)/atomicdata_classic.tar.xz"
tar -xf atomicdata_classic.tar.xz
cp input-newrun.txt input.txt
```

The model folder now holds the model (`model.txt.zst` and `abundances.txt.zst`), the atomic data, `input.txt`, and
`vpkt.txt`. [Input files](inputfiles.md) describes each file.

The `compositiondata.txt` of the archive selects 26 elements: helium, and each element from carbon to zinc. The test has
its own `compositiondata.txt` with only iron, cobalt, and nickel, and the `rsync` command does not copy that file. This
example thus reads more atomic data than the test.

## 2. Look at the model

```sh
artistools inputmodel describe .
```

The model is 3D and has 10 x 10 x 10 = 1000 cells, and 695 of them contain matter. The total mass is 1.40 solar
masses. Each coordinate extends to a speed of 28920 km/s, so the corners of the grid are at 50100 km/s.

## 3. Select the options

Symlink the classic {term}`preset`:

```sh
cd artis
ln -s artisoptions_classic.h artisoptions.h
cd ..
```

Change two options in `artis/artisoptions.h`:

```c++
constexpr std::int64_t NUM_PACKETS = 1e6;
constexpr bool VPKT_ON = true;
```

[VPKT_ON](options.md#vpkt_on) switches on the virtual packets. It needs [POL_ON](options.md#pol_on), which the
classic preset already sets. With `POL_ON`, the code follows the Stokes parameters of each packet. The model is 3D, so
the run uses the Cartesian grid of `model.txt`, and [GRID_TYPE_OVERRIDE](options.md#grid_type_override) stays empty.

## 4. Set the observer directions

`vpkt.txt` gives the observer directions of the virtual packets. The file of the test has these values:

```text
3
1 0 -1
0 0 0
0
0 0.2 1.5
0
1 100
10
0
0.2 1.5
1 3500 6000
```

The first three lines are the most important:

1. the number of observer directions, which is 3;
2. the cosine of the polar angle theta of each direction. The three observers are on the positive z axis, in the
   plane z = 0, and on the negative z axis;
3. the azimuthal angle phi of each direction in degrees.

The lines after them keep the standard ranges. Each observer gets one spectrum with the full opacity, from 3 to 8
days and from 3500 to 10000 Angstroms. [Input files](inputfiles.md#vpkttxt) gives the meaning of each value, and
`artistools makevpktinput` writes a `vpkt.txt` for a model.

## 5. Set the timesteps and run

`input.txt` comes from the first job of the test, which runs 11 of 30 {term}`timesteps <timestep>`. Change the line
with the label 2, so that the job runs all the timesteps from 3 to 8 days:

```text
000 030                  #  2: timestep_start timestep_finish: ...
```

Build the code and check the input. You will plot the spectra at 5 days:

```sh
make -C artis
mpirun -np 4 artis/sn3d -c -t 5
```

The [input check](running.md#check-the-input-before-a-job) gives these two lines for the times:

```text
input check: the arrival times from 3.50 to 6.66 days have the light of all the ejecta, for a run that stops before timestep 30 at 8.00 days.
input check: the spectrum at 5 days is the spectrum of timestep 15, from 4.90 to 5.06 days. It has the light of all the ejecta.
```

The range of the {term}`arrival times <arrival time>` is narrow, because the corners of the Cartesian grid set the
speed of the escape surface (see [Plan a simulation](planning.md#the-time-range)). Then start the simulation:

```sh
mpirun -np 4 artis/sn3d &
tail -F output_0-0.txt
```

The log ends with the line `sn3d finished`. Press Ctrl+C to stop following the log.

## 6. Merge the files of the direction bins

`sn3d` writes one file of each type for each of the 100 direction bins into the folder `speclc_angle_res`. artistools
reads the merged files, and the [cluster scripts](clusters.md#what-the-job-scripts-do) merge them after a run. After
a manual run, merge them yourself:

```sh
python3 artis/scripts/mergeangleres.py
```

`artistools describe .` then lists the files of the model folder with the command that reads each one. It also gives
the number of direction bins and the number of virtual packet spectra.

## 7. Plot the direction bins

The number of a direction bin is 10 times its cos(theta) bin plus its phi bin (see
[Output files](outputfiles.md#the-direction-resolved-files)). The bins 0 to 9 thus look at the model from the
negative z axis, and the bins 90 to 99 look from the positive z axis. One bin gets only one hundredth of the escaped
packets, so its spectrum has ten times the noise of the spectrum of all directions. `--average-over-phi-angle` takes
the mean of the ten phi bins of each cos(theta) bin, which decreases the noise:

```sh
artistools plotspectra -t 5 . --plotviewingangle 0 90 --average-over-phi-angle
artistools plotlightcurves . --plotviewingangle 0 90 --average-over-phi-angle
```

:::{figure} images/directions_dirbins.png
:alt: Two spectra at 5 days, one for each pole of the model. Both have their largest flux below 4000 Angstroms and much noise.

The spectra at 5 days of the two cos(theta) bins at the poles of the model. Each spectrum is the mean of ten direction
bins.
:::

The noise is large, also for the mean of ten bins. The run has 1e6 packets, and one timestep of one cos(theta) bin
gets only a small part of them.

## 8. Plot the virtual packet spectra and the polarisation

Each event of a real packet sends a virtual packet to each observer of `vpkt.txt`, so the virtual packet spectrum of
a direction has many more contributions than a direction bin (see
[Methods and references](methods.md#the-polarisation-and-the-virtual-packets)). The numbers after `--plotvspecpol`
select the spectra in the sequence of `vpkt.txt`, from 0:

```sh
artistools plotspectra -t 5 . --plotvspecpol 0 1 2
```

:::{figure} images/directions_vspecpol.png
:alt: Three spectra from 3500 to 10000 Angstroms from the virtual packets. The three curves agree, and they have less noise than the direction bins.

The virtual packet spectra of the three observer directions of `vpkt.txt`, for the time bin that holds 5 days.
:::

The command sums the files of the ranks in the folder `vspecpol`, and it writes one file for each spectrum into the
model folder, e.g. `vspecpol_total-0.out`. The virtual packet spectra have their own time bins. The plot thus shows
the bin that holds 5 days, from 4.44 to 5.40 days.

Compare the two results before you use the virtual packet spectra. In this run, the spectrum of the first observer
direction has 72% of the flux of the cos(theta) bin at the same pole, between 3500 and 10000 Angstroms. An event in a
thick cell sends no virtual packet. In this test, the line with the label 19 of `input.txt` keeps each cell with a grey
optical depth of 3 or more thick for the whole run. The virtual packet spectra thus lack the light that escapes directly
from these cells.

The virtual packet spectra also hold the Stokes parameters Q and U. Plot the polarisation Q/I of the first observer
direction:

```sh
artistools plotspectra -t 5 . --plotvspecpol 0 --stokesparam Q/I
```

With 1e6 packets, the noise of Q/I is larger than its signal at each wavelength. A measurement of the polarisation
needs many more packets.

## 9. What a production run changes

- **The model and the grid.** A production model has many more cells. The cost and the memory increase with the number
  of cells (see [Plan a simulation](planning.md#the-grid)).
- **The packets.** A direction bin holds one hundredth of the escaped packets, so a spectrum of a direction bin needs
  many more packets than the spectrum of all directions. Use the virtual packets if you need only some directions.
- **The thick cells.** A thick cell sends no virtual packet. Set `num_grey_timesteps` and `optical_depth_is_thick` of
  `input.txt` for the times of the virtual packet spectra. The cells that emit the light must not be thick at these
  times (see [Plan a simulation](planning.md#the-first-timesteps)).
- **The observer directions.** Each direction and each spectrum of `vpkt.txt` increases the cost of an event of a real
  packet. Set the time range and the wavelength ranges of `vpkt.txt` to the ranges that you need.
- **The opacity choices.** `vpkt.txt` can give more than one spectrum for each observer, e.g. one without the line
  opacity of an element (see [Input files](inputfiles.md#vpkttxt)).
- **The checks.** Examine each warning of `artistools check`, as
  [Example: a nebular spectrum](example.md#8-check-the-results) does.

Next: [Make your own model](ownmodel.md).
