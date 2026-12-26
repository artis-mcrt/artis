# Testing

## The unit tests

The unit tests cover the numeric and parsing helpers and some physics functions, e.g. the Compton cross-section and the
triangular solve of the Spencer-Fano matrix. Build and run them:

```sh
make unittests && ./unittests
```

Continuous integration (CI) runs them for the classic and the {term}`NLTE` nebular {term}`presets <preset>`. The
harness is hand-written, so there is no gtest and no catch.

CI also runs them for the NLTE nebular preset with these three relativistic options true:

- [USE_RELATIVISTIC_DOPPLER_SHIFT](options.md#use_relativistic_doppler_shift)
- [USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time)
- [RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH](options.md#rpkt_estimators_use_comoving_path_length)

The last tests write a small model atom and a model with one cell into a temporary folder, and run the initialisation
of `sn3d`. The cell has a Planck radiation field with T_R = T_e and a dilution factor W = 1. In this thermodynamic
equilibrium, the tests compare these results with the known solution:

- the Saha-Boltzmann populations of the {term}`LTE` solver;
- the detailed balance of each rate and its inverse rate;
- the bound-free heating and the free-bound cooling of each ion;
- the sum of the cooling processes of the k-packets;
- the populations of the NLTE solver, which must be the Saha-Boltzmann populations.

The classic preset has no NLTE levels and uses the bound-free heating estimators. For that preset, the tests skip the
check of the bound-free heating and the check of the NLTE solver.

## The end-to-end tests

The `tests` folder holds small end-to-end test models. `tests/runtest.sh` runs one of them:

```sh
tests/runtest.sh kilonova_1d
```

`tests/runtest.sh --help` shows the names of the tests and of the steps, and `tests/runtest.sh --list` shows only the
names of the tests. The test job of
[ci.yml](https://github.com/artis-mcrt/artis/blob/main/.github/workflows/ci.yml) calls the same script. The script does
these steps:

1. It removes the {term}`model folder` `tests/kilonova_1d_testrun` of an earlier run. Then it runs
   `tests/setup_kilonova_1d.sh`, which downloads the atomic data of the test and makes the model folder again with the
   input files and an `artisoptions.h` for the test.
2. It builds `sn3d` and `exspec` from that `artisoptions.h` with the make options of CI, and copies them into the model
   folder. During the build, `artisoptions.h` of the repository folder is a symlink to the options of the test, so start
   no other build at that time. The script then moves your `artisoptions.h` back. The `sn3d` and `exspec` symlinks of
   the repository folder then point at the build of the test.
3. It checks the input with `sn3d -c` (see [Running sn3d](running.md)). Then it starts a new simulation and compares
   the checksums of the output files with `tests/kilonova_1d_inputfiles/results_md5_job0.txt`. For the test
   `classicmode_3d_formatversion2`, the step `formatcheck` comes between the two. It runs `sn3d -c` on the small 1D
   and 2D models of format version 2 in the folder `formatcheck_models` of the input files. It also runs `sn3d -c`
   on damaged copies of them. `sn3d` must read each model and must stop with the correct message for each damaged
   copy. A cylindrical model and a spherical model each use mirror symmetry in the plane z = 0. For each model, the
   script compares its masses with those of a full two-dimensional model in the same coordinates.
4. It checks the input and the {term}`restart files <restart file>` with `sn3d -c`, and it resumes the simulation from
   the restart files. It then removes the restart files and runs `exspec`.
5. It compares the checksums of the output files with `results_md5_final.txt`.

The script stops at the first step that fails, except a checksum step that finds different checksums. The other steps
then run, and at the end the script lists the files that differ and exits with an error status. To run only one step,
give the name of the step after the name of the test, e.g. `tests/runtest.sh kilonova_1d resume`. With `TESTMODE=ON`
in the environment, the build has the sanitizers and the extra assertions. The script then sets the two variables that
a run of such a build needs:

```sh
export ASAN_OPTIONS=detect_stack_use_after_return=1:detect_leaks=0
export OMPI_MCA_memory='^patcher'
```

Each test uses one preset and a reduced atomic dataset from a release of this repository.
`tests/atomic_data_release.txt` names the release, and `tests/setupfuncs.sh` holds the download command.

| Tests | Preset | Archive | Elements |
| --- | --- | --- | --- |
| `classicmode_1d_3dgrid`, `classicmode_3d*` | `classic` | `atomicdata_classic.tar.xz` | the classic dataset, with cross-sections in the v1 format |
| `kilonova_1d`, `kilonova_2d*`, `kilonova_3dspherical*` | `kilonova_lte` | `atomicdata_feconi.tar.xz` | Fe, Co, Ni |
| `nebular_1d_3dgrid*` | `nltenebular` | `atomicdata_feconi.tar.xz` | Fe, Co, Ni |
| `nltephotospheric_dynamic_ion_range_1d_1dgrid` | `nltephotospheric` | `atomicdata_hefeconi_fe_i_to_vii.tar.xz` | He, Fe, Co, Ni, with Fe I to Fe VII |
| `kilonova_1d_timedepnlte` | `kilonova_nlte` | `atomicdata_sryzrlace.tar.zst` | Sr, Y, Zr, La, Ce |

`kilonova_1d` is the quickest test. `nebular_1d_3dgrid` covers the physics that most changes touch, so it is the
default test for a change of the code.

This table gives the model of each test and the methods that the test adds to its preset. The setup script
`tests/setup_<name>.sh` holds each option that the test changes, or it calls a function of `tests/setupfuncs.sh` that
sets the option. Each test also sets a small `NUM_PACKETS`, and most tests set `KEEP_ESCAPED_GAMMAS`,
`RATECOEFF_TABLESIZE`, and the temperature limits. The table omits these options.

| Test | Model and grid | What the test adds to the preset |
| --- | --- | --- |
| `classicmode_1d_3dgrid` | a 1D model on a 3D Cartesian grid | the virtual packets with `VPKT_WRITE_CONTRIBS` |
| `classicmode_3d` | a 3D Cartesian model of format version 1 | the virtual packets with `VPKT_WRITE_CONTRIBS` and `VPKT_USE_BINNED_OPACITIES` |
| `classicmode_3d_formatversion2` | the model of `classicmode_3d` in format version 2 | the same options as `classicmode_3d`, and the step `formatcheck` |
| `kilonova_1d` | a 1D spherical model | `USE_LUT_PHOTOION` |
| `kilonova_1d_timedepnlte` | the model of `kilonova_1d` with scaled velocities and densities | the NLTE populations with the time term, the charge transfer reactions, the multibin radiation field, and the detailed bound-free estimators |
| `kilonova_2d` | a 2D cylindrical model | `USE_LUT_PHOTOION` |
| `kilonova_2d_barnesthermalisation` | the model of `kilonova_2d` | the `BARNES` thermalisation of the particles and of the gamma rays |
| `kilonova_2d_expansionopac` | the model of `kilonova_2d` | `RPKT_USE_BINNED_OPACITIES` and a thermalisation probability of 1 |
| `kilonova_2d_xcomgammaphotoion` | the model of `kilonova_2d` | `GAMMA_USE_XCOM_PHOTOION` |
| `kilonova_2dspherical` | a 2D spherical model of format version 2 | `USE_LUT_PHOTOION` |
| `kilonova_3dspherical` | a 3D spherical model of format version 2 | `USE_LUT_PHOTOION` |
| `kilonova_3dspherical_3dgrid` | the model of `kilonova_3dspherical` on a 3D Cartesian grid | `USE_LUT_PHOTOION`, and `GRID_TYPE_OVERRIDE` with 24 cells for each coordinate |
| `kilonova_3dspherical_mirror` | a 3D spherical model with mirror symmetry in the plane z = 0 | `USE_LUT_PHOTOION` |
| `nebular_1d_3dgrid` | a 1D model on a 3D Cartesian grid | `WRITE_ION_HEATING_COOLING_RATES` |
| `nebular_1d_3dgrid_limitbfest` | the model of `nebular_1d_3dgrid` | detailed bound-free estimators for the NLTE levels only, no Auger source term, `FREEBOUND_NU_ANALYTIC_EMISSIVITY_INTEGRAL`, and `RATECOEFF_INTEGRALS_USE_SIMPSON_RULE` |
| `nltephotospheric_dynamic_ion_range_1d_1dgrid` | the `model.txt` of `nebular_1d_3dgrid` with a different `abundances.txt`, on a 1D spherical grid | Fe I to Fe VII, 24 bins of the radiation field, and the output files of each rank (`WRITE_COMBINED_ALLRANK_OUT_FILES` false) |

[Installation](installation.md) lists the library and the commands that the script needs. The script writes the
checksums of the run into the model folder, e.g. `tests/kilonova_1d_testrun/results_md5_job0.txt`.

`tests/outputchecksums.sh` calculates each checksum from the decompressed data. It writes the file name without
`.zst`. The tests require `ZSTD=ON`, so the script also rejects a plain `.out` file, except a Slurm log.
A plain copy can hide a compressed file from a reader.

:::{note}
CI makes the reference checksums on an arm64 runner with g++-16, so a different compiler or CPU type can give
different checksums. Examine a local mismatch first as a real change of the results. Let CI give the decision. For a
change that must not alter the results, a mismatch in CI is an error in the change.
:::

## Continuous integration

CI runs on every push, except on a branch whose name starts with `classic`. For a branch that changes only text files,
e.g. most pages of `docs/`, the tests run no simulation. `ci.yml` finds such a branch from the files that changed since
its merge base on `main`, and `scripts/text_only_change.py` holds the list of the text files. The required checks of the
tests then pass in seconds. The merge queue and `main` always run the simulations.

CI builds with `REPRODUCIBLE=ON ZSTD=ON FASTMATH=OFF MAX_NODE_SIZE=2` and compares md5 checksums of the
output files with the reference checksums in the `tests/*_inputfiles` folders. It also compiles every
`artisoptions_*.h` preset with gcc and clang, and the classic and the NLTE nebular presets additionally with Apple
Clang, nvc++, and hipcc, including the GPU code paths. The GPU builds of the NLTE nebular preset have the three
relativistic options of [the unit tests](#the-unit-tests) true.

CI installs artistools. It reads the estimator files and `deposition.out` of each test, and the NLTE and radiation
field files of the tests that write them. It also plots the light curves, and the spectra of most tests. A change of
the format of these files fails CI there.

CI installs the artistools requirement of `tests/artistools_requirement.txt`. A pull request can set it to a branch of
artistools. The CI of `main` and of the merge queue accepts only a release, so change the file to a release before the
merge.

After the `kilonova_1d` test, CI runs `scripts/check_docs.py --quickstart-testrun tests/kilonova_1d_testrun`. This
check compares the values that the [Quickstart](quickstart.md) and [Plan a simulation](planning.md) quote for that test
with the output files of the run. Examples are the range of the arrival times and the time of the peak of the light
curve. Correct the text of the page when this check fails after an intended change of the results. A branch that
changes one of these two pages runs the simulations, because this check reads them.

Once each week, a separate workflow builds the site with the `linkcheck` builder of Sphinx and tests every link.

A change that must not alter the numerical results has to give identical checksums. For such a change, a mismatch is an
error in the change. A change that alters the results for a good reason needs new reference checksums, which the
"Update checksums" workflow writes.

## New reference checksums

Start the "Update checksums" workflow (`.github/workflows/updatechecksums.yml`) after a change that alters the results
for a good reason. Also start it after you add a test. The checksum steps of a new test compare nothing and give only a
warning, so CI passes. In all other cases, if each test of CI passes, the reference checksums are correct, and the
workflow is not necessary. The workflow needs write access to the repository, and the branch must be in
`artis-mcrt/artis`.

1. Wait until the CI run of the head commit of the branch is complete.
2. Make sure that only differences in the checksums caused any test failures. Stop if a test failed for another reason.
3. Make sure that only the tests that the change must affect have different checksums.
4. Start the workflow with the branch as the input. With gh 2.87.0 or later, the first command prints the URL of the new
   run, and the URL ends with the run ID. With an older gh, `gh run list --workflow updatechecksums.yml` shows the run
   ID. The second command waits for the run, and it fails if the run fails.

   ```sh
   gh workflow run updatechecksums.yml -f branch=<branch>
   gh run watch <run ID> --exit-status
   ```

5. If the run fails, read its log and correct the cause.
6. Read the log of the run. Make sure that it selected the artifact of the head commit.
7. Make sure that the CI run of the new commit passes.
8. Pull the new commit before your next push to the branch.

The workflow gets a token with write access, so it runs only from `main`, and the first command needs no `--ref`.
The workflow selects the nearest commit in the history of the branch with a complete CI artifact.
Each test needs both checksum files and their `.complete` markers.

- CI writes the marker for `results_md5_job0.txt` after `inputcheck` and `job0` succeed and the script writes the full
  file.
- The marker for `results_md5_final.txt` also requires `resume` and `exspec` to succeed and the script to write the full
  final file. For `nebular_1d_3dgrid`, CI removes this marker if the comparison with a simulation in one job fails.

CI can write both markers when the checksums differ. A failure of the separate `formatcheck` step also permits both
markers, but it fails the test. Do not start the workflow after this failure, a crash or a failed assertion.

If the workflow selects an older commit, it gives a warning. An older commit is correct only if the later commits
do not change the results. If the checksums differ from the reference checksums, the workflow pushes a commit with them.

## A new end-to-end test

A new test needs these parts:

- a setup script `tests/setup_<name>.sh`;
- a folder `tests/<name>_inputfiles/` with the input files of the model, e.g. `input-newrun.txt` and
  `input-resume.txt`, or with only the files that are different from the folder of another test;
- the entry `<name>` in the `testname` matrix of `.github/workflows/ci.yml`;
- the checks of the test in the required status checks of the ruleset of `main`, which are a setting of the repository
  on GitHub;
- the atomic data archive in the release that `tests/atomic_data_release.txt` names;
- a row in the table of the models and the methods on this page;
- a row in the table of the presets on this page, if no row there names the test.

The setup script does these steps:

1. It gets the atomic data archive with `getatomicdata`.
2. It makes the model folder `tests/<name>_testrun`.
3. In the model folder, it extracts the archive and copies the input files.
4. It makes the symlink `artis` to the repository folder. `sn3d` finds the files of `data/` through this symlink.
5. It copies a preset from `artis/` to `artisoptions.h` with `copypreset`. The function also makes the symlink
   `artisoptions_base.h` to the preset, so the log can compare the options with the committed preset.
6. It changes some options with `setoption`.

`tests/setupfuncs.sh` holds the functions that the setup scripts share.

- `getatomicdata` gets an atomic data archive.
- `prepare_model_folder` extracts the archive in the model folder and then copies the input files.
- `setup_classic_model` also makes the `artis` symlink, copies the classic preset and sets the packet count.
- `set_kilonova_rate_table` sets the size and the temperature limits of the rate table.
- `setup_nebular_options` makes the `artis` symlink, copies the nebular preset and sets the packet count and the rate
  table.
- `copypreset` copies a preset and makes the symlink `artisoptions_base.h`.
- `setoption` changes the value of an option in `artisoptions.h`.
- `setnlevelsmax` sets the maximum number of levels of each ion in `compositiondata.txt`.

The setup script of a variant first copies the input folder of the other test. Then it copies its own input folder
with `rsync --ignore-times`. The input folder must hold at least one file. Git keeps no empty folder.

`ci.yml` keeps each archive in a cache. Each cache step selects the tests with an `if` condition on their names. The
step of `atomicdata_feconi.tar.xz` takes each name that the other steps do not select. Make sure that these conditions
give the new test the cache of its archive. A new archive also needs its own cache step.

The plot steps of `ci.yml` also select a time from the start of the test name, e.g. `-t 200` for `nebular`. artistools
stops with an error if this time is outside the valid time range of the test. Make sure that the time of each plot
step is in the valid time range of the new test.

Each step of the test jobs in `ci.yml` has a condition on `TEXT_ONLY_CHANGE`, so a branch that changes only text files
runs no simulation. Give each new step of these jobs, e.g. a cache step or a plot step, the condition
`env.TEXT_ONLY_CHANGE != 'true'`.

`tests/runtest.sh` finds the test from its setup script. Commit the test with no reference checksums. A checksum step
without a reference file compares nothing and gives a warning. After the first complete CI run, the "Update checksums"
workflow writes the reference checksums.

A new test must run in CI in about ten minutes or less. Each push runs the full matrix, except for a branch that changes
only text files.
