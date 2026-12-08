# Validation with published results

The [end-to-end tests](testing.md) compare the checksums of the output files. A checksum shows a change of the results,
but it does not show a correct result. The folder `validation` holds the setup of a model from a published comparison
of codes. The script `scripts/validation_blondin2022.py` measures the difference of a run from the published results.
Continuous integration does not run the validation, because a full run of the model takes many core hours.

## The comparison of radiative transfer codes

[Blondin et al. (2022), A&A, 668, A163, doi:10.1051/0004-6361/202244134, arXiv:2209.11671](https://ui.adsabs.harvard.edu/abs/2022A%26A...668A.163B/abstract)
compares radiative transfer codes on four models of Type Ia supernovae:

- toy01;
- toy06;
- DDC10;
- DDC25.

The data repository [sn-rad-trans/data1](https://github.com/sn-rad-trans/data1) holds the input models and the results
of each code. The code name `artis` is the version of ARTIS with the classic preset, and `artisnebular` is the version
with the non-LTE nebular treatment of
[Shingles et al. (2020), MNRAS, 492, 2029-2043, doi:10.1093/mnras/stz3412](https://ui.adsabs.harvard.edu/abs/2020MNRAS.492.2029S/abstract).

The folder `validation/blondin2022_toy06` holds the setup of the model toy06 with the classic preset. The data
repository has `artis` results of toy06 from 4.1 days to 78.9 days. toy06 has 0.6 M_sun of 56Ni and 0.4 M_sun of
intermediate-mass elements, in an ejecta mass of 1 M_sun with a kinetic energy of 10^51 erg.

The data repository has no licence file, and the paper gives no terms of use for it. This repository therefore holds
no copy of its files. The script downloads three files at run time from one fixed commit of the data repository,
and it checks the SHA-256 checksum of each file:

- `input_models/snia_toy06_2d.dat`: the toy06 model at 2 days;
- `toy06/lbol_edep_toy06_artis.txt`: the published bolometric light curve;
- `toy06/spectra_toy06_artis.txt`: the published spectra.

The script keeps the downloads in `validation/downloads`, which git ignores.

## The source of each value

The table gives the source of each value of the setup. The text "not in the paper" marks each value that the paper
does not give. The published `artis` results come from an earlier version of ARTIS, and the data repository does not
hold the input files of that run. A value that the paper does not give can therefore differ from the published run.

| Value | Setting | Source |
| --- | --- | --- |
| The model | the 807 shells of 50 km/s of `snia_toy06_2d.dat`, without a change | Sections 2.1 and 4.1.1 of the paper |
| `t_model` of `model.txt` | 2 days | the snapshot time of the model file (Section 4.1.1) |
| The mass fractions | the columns 13 to 21 of the model file, at 2 days, and the Ti mass fraction of column 8 | Section 4.1.1 |
| `q` of `model.txt` | a T^4 / rho, with the temperature T of column 12 and the radiation constant a | Section 2.1 and Eq. 8: the radiation energy of each shell at 2 days. The paper gives T, and the conversion to q is not in the paper. |
| The preset | `artisoptions_classic.h` | Section 3.1 and Table 2: LTE excitation, an approximate non-LTE ionisation, and no non-thermal particles |
| The grid | `GRID_TYPE_OVERRIDE` `GridType::CARTESIAN3D` with the 100^3 cells of the preset | Section 3.1 |
| The atomic data | `atomicdata_classic.tar.xz` of the test release, with the 26 elements of Table 5 | Table 5 of the paper. With one level for the top ion of each element, the numbers of levels and lines of Ca, S, and Ti to Ni agree with Table 5. The other elements have small differences, e.g. Si has 9115 lines and Table 5 gives 8984. |
| `ntimesteps`, `tmin_days`, `tmax_days` | 200 logarithmic timesteps from 2 to 120 days | not in the paper. The midpoints of the timesteps 35 to 179 of this grid agree with the 145 times of the published files to 0.01 days. |
| `timestep_finish` | 200, the whole model | The light from the whole model arrives until 92 days (see below). This is after the last published time. |
| `NUM_PACKETS` | 5e8, the value of the preset | not in the paper |
| `num_lte_timesteps` | 5 | not in the paper. The value of `scripts/input-template.txt`. |
| `optical_depth_is_thick num_grey_timesteps` | 3.0 999 | not in the paper. The values of `scripts/input-template.txt`. |
| `pre_zseed` | -1, a random seed | not in the paper |
| The other options of the preset | the values of `artisoptions_classic.h` | not in the paper. The paper describes the method, but not each option value. |

The paper does not say which quantity the published `artis` light curve holds. At each of four published times, the
published luminosity agrees within 1% with the integral of the published spectrum over all wavelengths. The script
compares it with column 2 of `light_curve.out`, which is the luminosity of all escaped r-packets. This is the
integral of `spec.out` over all wavelengths.

## Run the model

`setup.sh` makes a new model folder. It downloads the atomic data and the model file, and it writes these files:

- `model.txt`;
- `abundances.txt`;
- `input-newrun.txt`;
- `artisoptions.h`.

`build.sh` builds `sn3d` and `exspec` with the
`artisoptions.h` of the model folder, and copies them into that folder. Run both from the repository folder:

```sh
validation/blondin2022_toy06/setup.sh ~/toy06_run
validation/blondin2022_toy06/build.sh ~/toy06_run
```

During the build, `artisoptions.h` of the repository folder is a symlink to the options of the model folder. Start no
other build at that time. After the build, `build.sh` moves your `artisoptions.h` back. Put make options after the model folder,
e.g. `validation/blondin2022_toy06/build.sh ~/toy06_run OPENMP=ON`.

Then run `sn3d` in the model folder. The paper says that the ARTIS runs of the comparison used about 1000 cores for one
to two days. [Runs on a cluster](clusters.md) gives the job scripts, and [Plan a simulation](planning.md) gives the cost
of the packets and the timesteps.

```sh
cd ~/toy06_run
mpirun -np 960 ./sn3d
```

`sn3d` writes `light_curve.out` and `spec.out` at each timestep, so the script needs no run of `exspec`. The script
also reads the files of `exspec`, which have the same names.

The light of the far side of the ejecta reaches the observer later than the light of the near side (see
[Troubleshooting](troubleshooting.md)). The script therefore uses only the timesteps between tmin (1 + v_esc / c) and
t_end (1 - v_esc / c), with the rule of artistools. t_end is the end of the last timestep of the run, and v_esc is the
speed of the corners of the 3D grid. For toy06, v_esc is 0.233 c, so the full run has light from the whole model from
2.47 to 92 days.

A short run with few packets tests the setup and the scripts, but its noise is too large for a validation.
`setup.sh` takes the value of `NUM_PACKETS` and the stop timestep as the second and the third argument:

```sh
validation/blondin2022_toy06/setup.sh ~/toy06_short 2e5 58
```

The light of this run arrives from the whole model until 5.03 days. The timestep 44 has its midpoint at 4.97 days, so
this run covers the first epoch that the script compares.

## Compare the results

The subcommand `published` compares a model folder with the published `artis` results of toy06:

```sh
scripts/validation_blondin2022.py published ~/toy06_run
```

The subcommand `folders` compares a model folder with a second model folder of the same model. Use it to measure the
Monte Carlo noise. For example, the two model folders can have runs with a difference in one of these items:

- the seed;
- the number of threads;
- the CPU type;
- the compiler.

A difference from the published results is a useful result only if it is larger than this noise.

```sh
scripts/validation_blondin2022.py folders ~/toy06_run_b ~/toy06_run
```

The second model folder is the reference. Both subcommands print the same measures.

For the bolometric light curve, the script uses each reference time that is inside the time range of the model
timesteps that it uses. A model timestep with a midpoint within 0.01 days of the reference time gives the model
luminosity. Otherwise the script interpolates linearly between two model timesteps, and it prints the number of each case. It prints:

- the mean of L_model / L_reference - 1, and the mean and the maximum of its absolute value;
- the maximum luminosity of the model and of the reference at the common times, with their times. This is the maximum
  of the values, not a fit.

For the spectra, the script uses the epochs 5 days, the time of the maximum reference luminosity, and 50 days. These
are the epochs of the figures 11 and 12 of the paper that the published `artis` results cover. The figures show 3000
to 10000 Angstrom, and the script uses the same range. `--epochs` and `--wavelength-range` change them. At each epoch,
the script takes the nearest reference spectrum and the model spectrum of the same timestep. It prints:

- the integral of L_lambda of the model over the integral of the reference, minus 1;
- the integral of |L_lambda,model - L_lambda,reference| over the integral of the reference. This is the fraction of
  the luminosity that differs.

`--print-each-time` also prints the luminosities at each time of the light curve.

## Tolerances

The script prints the measured differences, and it gives no pass or fail. A physical tolerance needs the noise of a
full run and a decision of the maintainers, so the repository gives no tolerance at this time.
