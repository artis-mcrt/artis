# Make your own model

This page makes a small 1D model with [artistools](https://github.com/artis-mcrt/artistools), checks it, and runs it.

Always use artistools to write `model.txt` and `abundances.txt`. Do not write these files by hand or with your own
code. artistools writes the correct layout for `sn3d`, and its commands read the same files.

The model of this page has 1 solar mass of iron-group ejecta in 20 shells. The density is exponential in the velocity,
and the inner shells hold Ni56. It is a test of the method and not a model of a real transient.

## 1. Make the model folder

Run these commands in a clone of `https://github.com/artis-mcrt/artis.git`, e.g. the clone of the Quickstart. The
commit of that clone must be on GitHub, because the script clones from the URL of `origin`.

The script makes the model folder and clones the branch `release` into its subfolder `artis`, so that the options of
section 4 belong to this model only. The `git` command then checks out the commit of your clone in place of `release`.
The `cp` command copies the template of `input.txt` of that commit, because the lines of `input.txt` can change between
versions. The last two commands download the atomic data of the tests and unpack it:

```sh
scripts/new-model-folder.sh ~/ownmodel
git -C ~/ownmodel/artis checkout --detach "$(git rev-parse HEAD)"
cd ~/ownmodel
cp artis/scripts/input-template.txt input.txt
curl -fLO "https://github.com/artis-mcrt/artis/releases/download/$(cat artis/tests/atomic_data_release.txt)/atomicdata_feconi.tar.xz"
tar -xf atomicdata_feconi.tar.xz
```

`artis/tests/atomic_data_release.txt` names the release that holds the archive.

The archive supplies atomic data for iron (Fe), cobalt (Co), and nickel (Ni).
This model uses nickel for the radioactive material and iron for the stable material.
The decay of Ni56 also produces cobalt.

## 2. Make the model files with artistools

### From the output of a different code

If your model comes from one of these sources, use the command of artistools for it:

| Source | Command |
| --- | --- |
| A `SN_HYDRO_DATA` snapshot of CMFGEN | `artistools inputmodel fromcmfgen` |
| An end-to-end kilonova model | `artistools inputmodel from_e2e` |
| A particle snapshot `ejectasnapshot.dat` | `artistools inputmodel maptogrid`, and then `artistools inputmodel makeartismodelfromparticlegridmap` |
| One trajectory of a nuclear network | `artistools inputmodel makeartismodelfromsingletrajectory` |
| A white dwarf detonation model of Shen et al. (2018) | `artistools inputmodel makeartismodelfromshen2018` |
| An ARTIS model that needs fewer dimensions or cells | `artistools inputmodel makeartismodel` |

The reference is Shen K. J., Kasen D., Miles B. J., Townsley D. M. (2018), The Astrophysical Journal, 854, 52,
doi:10.3847/1538-4357/aaa8de.

`artistools inputmodel --help` lists all the commands with an example of each one. Add `--help` after the name of a
command to see its arguments.

### From your own profile

For a different source, calculate the properties of the cells in Python. Then give them to the function
`save_modeldata()` of artistools, which writes the files. The example of this page uses this method.

Put this script into the {term}`model folder` as `make_model.py`:

```python
# /// script
# requires-python = ">=3.13"
# dependencies = ["artistools>=2026.12.16"]
# ///
"""Make a 1D ARTIS model with an exponential density profile."""

import math

import artistools as at
import polars as pl

MSUN_G = 1.989e33
DAY_S = 86400.0
KM_CM = 1.0e5

t_model_days = 1.0
ncells = 20
v_max_kms = 15000.0
v_scale_kms = 3000.0  # the e-folding velocity of the density
mass_total_msun = 1.0
v_ni56_max_kms = 6000.0  # the Ni56 is inside this velocity
x_ni56_inner = 0.7

shells = (
    pl.DataFrame({"inputcellid": range(1, ncells + 1)})
    .with_columns(vel_r_max_kmps=v_max_kms * pl.col("inputcellid") / ncells)
    .with_columns(vel_r_min_kmps=pl.col("vel_r_max_kmps").shift(1, fill_value=0.0))
    .with_columns(
        volume_cm3=4.0 / 3.0 * math.pi * (KM_CM * t_model_days * DAY_S) ** 3
        * (pl.col("vel_r_max_kmps") ** 3 - pl.col("vel_r_min_kmps") ** 3),
        # the density at the middle velocity of the shell, before the scaling to the total mass
        rho_unscaled=(-(pl.col("vel_r_min_kmps") + pl.col("vel_r_max_kmps")) / 2.0 / v_scale_kms).exp(),
        X_Ni56=pl.when(pl.col("vel_r_max_kmps") <= v_ni56_max_kms).then(x_ni56_inner).otherwise(0.0),
    )
    .with_columns(
        rho=pl.col("rho_unscaled") * mass_total_msun * MSUN_G / (pl.col("rho_unscaled") * pl.col("volume_cm3")).sum()
    )
)

# the density and the nuclide mass fractions of each shell
dfmodel = shells.select(
    "inputcellid", "vel_r_max_kmps", "X_Ni56", logrho=pl.col("rho").log10(), X_Fegroup=pl.lit(1.0)
)

# the element mass fractions of each shell, which include the radioactive nuclides
dfelabundances = shells.select("inputcellid", X_Fe=1.0 - pl.col("X_Ni56"), X_Ni=pl.col("X_Ni56"))

at.inputmodel.save_modeldata(dfmodel, outpath=".", t_model_init_days=t_model_days, dfelabundances=dfelabundances)
```

Then run it with [uv](https://docs.astral.sh/uv/), which the [Quickstart](quickstart.md) installs. The comment at the
start of the script names artistools, and uv installs it for the script:

```sh
uv run make_model.py
```

The script gives two tables to `save_modeldata()`. Each table has one row for each shell:

- `dfmodel` has the outer velocity in km/s, the base-10 logarithm of the density in g/cm³, and the mass fractions of
  the radioactive nuclides. The density applies at the snapshot time `t_model_init_days`. artistools writes 0 for a
  standard nuclide without a column, e.g. `X_Co56`.
- `dfelabundances` has the mass fraction of each element. artistools writes 0 for an element without a column.

In the first shell, `X_Ni56` and `X_Ni` are both 0.7, because they describe the same mass. The iron column `X_Fe` has
the remaining 0.3. `X_Fegroup` is 1.0 because all the mass is in iron-group elements.

artistools writes the compressed files `model.txt.zst` and `abundances.txt.zst`. A build of `sn3d` with libzstd reads
them directly. For a build without libzstd, make the plain files with `zstd -d model.txt.zst abundances.txt.zst`.
After each later change of the model, run this `zstd` command again with `-f`. `sn3d` uses a plain file and not the
compressed file if both are present.

## 3. Check the model

```sh
artistools inputmodel describe .
```

Compare the output with the values for this model.

| Quantity in the output | Expected value |
| --- | --- |
| Snapshot time | 1 day |
| Number of shells | 20 |
| `vmax` | 15,000 km/s |
| `M_tot_rho` (sum of density times volume) | 1.000 solar mass |
| `M_tot_elem` (sum of the element masses) | 1.000 solar mass |
| Fe and Ni at the snapshot time | 0.740 and 0.260 solar masses |

For a model made from a hydrodynamic simulation, compare these masses with the masses in the original snapshot.
Use the density and the shell volumes at the same time. In homologous expansion, a time that is two times larger gives
volumes that are eight times larger and densities that are eight times smaller.

`artistools plotdensity .` plots the enclosed mass and the mass per unit velocity against the velocity.

## 4. Select the options and the times

Select the {term}`preset` that is nearest to the model (see [Option presets](presets.md)), and set a small packet count:

```sh
cd artis
ln -s artisoptions_classic.h artisoptions.h
```

Change `NUM_PACKETS` in `artisoptions.h` to `1e5`, and then build:

```sh
make
cd ..
```

`artisoptions.h` is a symlink, so `git -C artis restore artisoptions_classic.h` in the model folder removes the change.

Change these lines of `input.txt`, and keep the comment of each line:

```text
20                       #  1: ntimesteps ...
000 004                  #  2: timestep_start timestep_finish ...
2 30                     #  3: tmin_days tmax_days ...
3                        # 18: num_lte_timesteps
3.0 3                    # 19: optical_depth_is_thick num_grey_timesteps
```

`tmin_days` must be at or after the snapshot time of `model.txt`, or the run stops. This job runs the first four
{term}`timesteps <timestep>`. [Plan a simulation](planning.md) says what each value does.

## 5. Check the input and run

```sh
mpirun -np 4 artis/sn3d -c
```

The standard output has the line `input check: complete` when the check finds no error. Read the warnings of the
check:

```sh
grep warning inputcheck/output_0-0.txt
```

[Troubleshooting](troubleshooting.md#warnings-that-need-a-check-of-the-input) gives the warnings that need a change of
the input. A run with the Fe, Co, and Ni data of this page gives a warning that compares the levels of the ground term
of Co III with its photoionisation targets. The tests give the same warning.

Then start the run:

```sh
mpirun -np 4 artis/sn3d
```

Look for the lines `timestep 3 is complete` in `output_0-0.txt`. To run the remaining timesteps, set
`timestep_finish` in `input.txt` to 20 and start `sn3d` again (see [Plan a simulation](planning.md)).

## What a real model changes

- **The composition.** Add a column to `dfelabundances` for each element with a significant mass, e.g. `X_Si`. Use an
  atomic database that holds these elements (see [Atomic and model data](data.md)).
- **The nuclides.** Add a column `X_<nuclide>` to `dfmodel` for each other radioactive nuclide, e.g. `X_Ni57` and
  `X_Co57`. A nuclide without decay data in `sn3d` does not decay. The log names each such nuclide.
- **The packets and the shells.** Increase `NUM_PACKETS`, and use enough shells to resolve the density and the
  composition.
- **The geometry.** `save_modeldata()` also writes 2D and 3D models. Its documentation string gives the columns and the
  metadata of each type of grid. This command shows it:

  ```sh
  uv run --python 3.14 --with artistools python -c "import artistools as at; help(at.inputmodel.save_modeldata)"
  ```

Next: [Plan a simulation](planning.md).
