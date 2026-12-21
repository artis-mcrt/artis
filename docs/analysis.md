# Analyse the results

[artistools](https://github.com/artis-mcrt/artistools) reads the output files of a {term}`model folder`. The
[Quickstart](quickstart.md) says how to install it. Each command takes the model folder as a positional argument, and
`.` is the current folder. Put the model folder before an option that takes more than one value, e.g. `--filter`. Each plot command writes a PDF file into the current folder. `--help` after a command lists
its options.

## Start with the checks

```sh
artistools describe <model folder>
artistools check <model folder>
artistools logsummary --ranks all <model folder>
```

`describe` gives the grid, the {term}`timesteps <timestep>`, and the options of the run.
It also names the command that reads each output file.
Some versions report `No ion has the ion stage 0` for an element with no ions in `compositiondata.txt`.
In that case, use the [Quickstart commands](quickstart.md#4-look-at-the-results) to examine the model and the timesteps.

`check` gives one row for each check of the results. A warning or an error gives an exit status of 1.
The row `log messages` counts the messages of {term}`rank` 0.
Use `logsummary --ranks 0` to see these messages by type.
Use `logsummary --ranks all` to include the cells that other ranks update.

The row `energy` compares the time integrals of the bolometric luminosity and the deposition rate.
The check weights each quantity by time. The ratio can differ from 1 if the ejecta store substantial thermal energy
at either end of the interval.

## Commands for each task

| Task | Command |
| --- | --- |
| the bolometric light curve | `artistools plotlightcurves <model folder>` |
| the light curves of some filters | `artistools plotlightcurves <model folder> --filter B V` |
| the deposition of the decay products | `artistools plotlightcurves <model folder> --deposition gamma betaplus` |
| the spectrum at one time | `artistools plotspectra -t <days> <model folder>` |
| the spectrum by emission and absorption process | `artistools plotspectra -t <days> --emissionabsorption <model folder>` |
| the emission of each element | `artistools plotspectra -t <days> --showemission --groupby element <model folder>` |
| the spectrum from the packet files | `artistools plotspectra -t <days> --frompackets <model folder>` |
| the spectra of each timestep as text | `artistools writespectra <model folder>` |
| an estimator of one cell against the timestep | `artistools plotestimators Te -x timestep --cell <cell> <model folder>` |
| estimators of all cells at one time | `artistools plotestimators <model folder> -t <days> -p Te nne` |
| the populations of one ion | `artistools plotnltepops Fe --ion-stages 2 --cell <cell> -t <days> <model folder>` |
| the radiation field of a cell | `artistools plotradfield --cell <cell> -t <days> <model folder>` |
| the deposition rates of the cells | `artistools deposition <model folder>` |
| the time that each rank took | `artistools plotlogfiles <model folder>` |
| the core hours of all jobs | `artistools corehours <model folder>` |

By default, `plotspectra` requires the entire timestep to lie within the
[range of arrival times](planning.md#the-time-range).
The row `arrival times` of `artistools check` gives that range. `plotnltepops` needs a run with {term}`NLTE` levels.

## Direction-resolved results

A 2D or a 3D input model gives an r-packet spectrum and a light curve for each direction bin.
A 1D input model gives only the angle average of the r-packets, even on a 3D propagation grid.
The gamma-ray files always give the angle average. The [virtual packets](outputfiles.md#the-virtual-packet-files)
use the directions in `vpkt.txt`.

If you ran the simulation manually, [merge the direction bins](exspec.md#read-the-spectra-of-each-direction) before you plot the spectra or light curves.
Each number after `--plotviewingangle` selects one bin.

```sh
artistools plotspectra -t <days> <model folder> --plotviewingangle 0
artistools plotlightcurves <model folder> --plotviewingangle 0 10
artistools plotspherical <model folder>
```

`plotspherical` draws a direction map from the escaped packets.

## Is the packet count sufficient?

```sh
artistools check --frompackets <model folder>
```

The row `packet noise` gives the largest relative noise of a timestep and the noise at the peak.
Check the time of the largest value against the row `arrival times`.
A timestep outside that range can have very few packets. For each timestep,
that noise is the square root of the sum of the squared packet energies, divided by the sum of the packet energies.
The check reads the packet files, so it is slow. With packets of equal energy, 100 times more packets give 10 times
less noise (see [Plan a simulation](planning.md#the-packets)).

The {term}`estimators <estimator>` have their own noise, and the check above does not measure it. Run the model again with a different
packet count, and compare T_e and the ionisation of the cells. The results are sufficient when the difference is small
for your purpose.

## Is the timestep count sufficient?

Run the model again with more timesteps. Compare the light curve, the spectra, and T_e of the cells at the same times.
Also examine these points:

- Plot T_e of a cell against the timestep, and look at the first timesteps after the {term}`LTE` and the grey timesteps. The
  gas state needs some timesteps to become stable (see [Plan a simulation](planning.md#the-first-timesteps)).
- A warning `timestep ... has a width of ... times its midpoint time` in the log says that a timestep is too wide for
  the time-dependent solutions.
- The row of the temperature limits of `artistools check` gives the cells at `MINTEMP` or `MAXTEMP`.
