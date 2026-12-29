# Atomic and model data

A simulation reads three sets of data:

1. the physics data of the repository;
2. an atomic database;
3. a model of the ejecta.

[Input files](inputfiles.md) gives the format of each file. The atomic database and the model go in the
{term}`model folder`.

## The physics data of the repository

`data/` holds the data that comes with the code:

- the decay data of the alpha, beta-minus, and fission decays;
- the gamma-ray lines of many nuclides;
- the collisional ionisation and Auger tables;
- the electron binding energies;
- the rates of the charge transfer reactions.

Keep the source code in a subfolder `artis` of the model folder. The code then finds these files in `artis/data`, and
you copy nothing.

This table gives the source of each file that the code reads. Cite these sources when you describe the method of your
results. [Input files](inputfiles.md#the-physics-data-files-of-data) gives the format of each file.

| File | Content | Source |
| --- | --- | --- |
| `betaminusdecays.txt`, `alphadecays.txt`, `fissiondecays.txt` | the mean lives, the branching ratios, the Q values, and the mean energies of the decay products | the decay data of ENDF/B-VII.1: Chadwick et al. (2011), Nuclear Data Sheets, 112, 2887-2996, doi:10.1016/j.nds.2011.11.002. The selection of the nuclides is from the [HeatingRate](https://github.com/hotokezaka/HeatingRate) code of Hotokezaka. |
| `fissionproducts_GEF_100keV.txt` | the yields of the products and the Q values of the spontaneous fissions | The file names no source. Its name gives the GEF model code: Schmidt, Jurado, Amouroux & Schmitt (2016), Nuclear Data Sheets, 131, 107-221, doi:10.1016/j.nds.2015.12.009. |
| `gamma_<nuclide>.txt` | the gamma-ray lines of a nuclide | The files name no source. The command `makeartisgammaspecfiles` of [artisatomic](https://github.com/artis-mcrt/artisatomic) writes such files from the decay tables of NuDat 3. For Fe52 and Mn52, `decay.cc` names Yang Dong & Huo Junde (2015), Nuclear Data Sheets, 128, 185-314, doi:10.1016/j.nds.2015.08.003. |
| `collion.txt` | the fit coefficients of the impact ionisation cross-section of each shell | Arnaud & Rothenflug (1985), A&AS, 60, 425-457, bibcode 1985A&AS...60..425A and Arnaud & Raymond (1992), ApJ, 398, 394-406, doi:10.1086/171864, for the formula of Younger (1981), J. Quant. Spectrosc. Radiat. Transfer, 26, 329-337, doi:10.1016/0022-4073(81)90127-8. The file also holds nine rows for cobalt, and no file names their source. |
| `binding_energies_lotz1970.txt` | the binding energies of the subshells of the neutral atoms | Lotz (1970), J. Opt. Soc. Am., 60, 206-210, doi:10.1364/JOSA.60.000206 |
| `electron_shell_occupancy.txt` | the number of electrons in each subshell of the neutral atoms | The file names no source. |
| `auger-km1993-table2.txt` | the energies and the probabilities of the Auger electrons after an ionisation of an inner shell | Kaastra & Mewe (1993), A&AS, 97, 443-482, bibcode 1993A&AS...97..443K |
| `chargetransfer.txt` | the fits of the rate coefficients of the charge transfer reactions | The header of the file names the source of each reaction (see [Methods and references](methods.md#the-nlte-populations)). |
| `xcom_photoion_data.txt` | the photoelectric cross-sections of the elements for gamma rays | Berger, Hubbell, Seltzer, Chang, Coursey, Sukumar, Zucker & Olsen (2010), XCOM: Photon Cross Sections Database, NIST Standard Reference Database 8 (XGAM), doi:10.18434/T48G6X |

`decay.cc` holds the decay data of the nine nuclides that need a
[gamma-ray line file](inputfiles.md#the-gamma-ray-line-files). Its comments name the evaluations for Ni56 and Co56, for
Fe52 and Mn52, and for Sc44. The `*-reference.txt` files of `data/` hold the notes of the original tables. The code does
not read them, and it does not read `collion-auger.txt` or `auger-km1993-table3.txt`.

## The atomic database

A run reads the levels, the lines, and the photoionisation cross-sections of each ion from the model folder:

- `adata.txt`: the energy levels of each ion;
- `transitiondata.txt`: the lines of each ion;
- `phixsdata_v2.txt` or `phixsdata.txt`: the photoionisation cross-sections;
- `compositiondata.txt`: the filter on the elements, the ion stages, and the level counts.

`compositiondata.txt` selects what the code reads from a database, so one database serves models of different
composition. A larger level count gives a slower run and a larger memory use.

The end-to-end tests use reduced datasets with few elements (see [Testing](testing.md)). They are not fit for a
production run.

### A database for a production run

For the nebular phase of a Type Ia supernova, use the dataset of [Shingles et al. (2022), MNRAS, 512, 6150-6163,
doi:10.1093/mnras/stac902](https://ui.adsabs.harvard.edu/abs/2022MNRAS.512.6150S/abstract). Download it into the model
folder and unpack it there:

```sh
curl -fLO https://github.com/artis-mcrt/artis/releases/download/v2026.5.15/atomicdata_shinglesetal2022.tar.zst
tar --zstd -xf atomicdata_shinglesetal2022.tar.zst
```

GNU tar calls the `zstd` command for a `.zst` archive. The package of the library, e.g. `libzstd-dev`, supplies no such
command, so install the package `zstd` as well.

The dataset holds 41 ions of the 11 elements of a Type Ia model:

- C I to C IV, O I to O IV, Si I to Si IV, S I to S IV, Ar I to Ar IV, and Ca I to Ca IV;
- Ne I to Ne III, and Mg I to Mg II;
- Fe I to Fe V, Co II to Co IV, and Ni II to Ni V.

Use it with the `nltenebular` {term}`preset` of [Option presets](presets.md). The dataset also holds `recombrates.txt`,
so the code calibrates the recombination rate of each ion at `RECOMBCALIBRATION_T_ELEC`.

Column 5 of its `compositiondata.txt` is -1, so a run reads every level of each ion. Put a level count there for a
quicker run. A build without libzstd reads no compressed input file, so decompress each `.zst` file of the archive.

### A database from artisatomic

The repository has no production database for the other model types, e.g. for a kilonova. Make one with
[artisatomic](https://github.com/artis-mcrt/artisatomic), which converts atomic data of several published sources into
the ARTIS format. An archive that artisatomic made holds an `atomic_data_logs` folder with the log of that conversion
for each ion.

This example makes the files for neodymium from the Japan-Lithuania opacity database for kilonovae of Tanaka, Kato,
Gaigalas & Kawaguchi (2020), MNRAS, 496, 1369-1392, doi:10.1093/mnras/staa1576. That database holds the ion stages I to
IV of most elements from iron (Z = 26) to radium (Z = 88). artisatomic needs Python 3.13 or later:

```sh
git clone https://github.com/artis-mcrt/artisatomic.git
cd artisatomic
python3 -m pip install -e .
(cd atomic-data-tanaka-jplt && . ./setup_jplt_data.sh)
(cd atomic-data-hillier && . ./setup_cmfgen_data.sh)
printf '%s\n' '[[60, [[1, "tanakajplt"], [2, "tanakajplt"], [3, "tanakajplt"], [4, "tanakajplt"], [5, "gsnist"]]]]' > nd.json
makeartisatomicfiles -ionhandlersfile nd.json --output-folder artis_files_nd
```

The commands do these tasks:

- The two setup scripts download the datasets. The download of the first script has 1.4 GiB, and the download of
  the second script has 363 MiB.
- `nd.json` selects the ions and the reader of each ion. The entry of an element holds its atomic number and one pair
  for each ion stage. Nd I to Nd IV come from the database. Nd V is the top ion, and the `gsnist` reader gives only its
  ground level.
- The database has no photoionisation cross-sections. artisatomic then writes hydrogenic cross-sections, and it reads
  the hydrogen tables of the CMFGEN dataset for them. The second setup script gets that dataset.

The folder `artis_files_nd` then holds `adata.txt`, `transitiondata.txt`, `phixsdata_v2.txt`, and `compositiondata.txt`.
Copy these four files into the model folder. `artisatomiclog.txt` in the same folder gives the source and the warnings
of each ion. Read it before you use the files. To add an element, add its entry to the list of `nd.json`. The
[documentation of artisatomic](https://artisatomic.readthedocs.io) describes the other data sources and the rules of the
ion selection.

Run the [input check](running.md#check-the-input-before-a-job) after you copy the files. It reads the atomic data, and
it lists the elements of the model that have no ion in `compositiondata.txt`.

## The model of the ejecta

All models need `model.txt` for the grid, the density of each cell, and the nuclide mass fractions.

Always use [artistools](https://github.com/artis-mcrt/artistools) to write the model files. Do not write them by hand or
with your own code. `artistools inputmodel` has converters for the output of other codes, e.g. CMFGEN. The function
`save_modeldata()` writes a model from your own profile. [Make your own model](ownmodel.md) gives the procedure.

artistools writes one of two format versions:

- Format version 1 requires `abundances.txt` for the element mass fractions. If the opacity needs the electron fraction,
  supply a `Ye` column in `model.txt` or a `Ye.txt` file.
- [Format version 2](inputfiles.md#format-version-2) gives the element mass fractions in `model.txt`. Supply the
  `Ye` column there if the opacity needs the electron fraction. `sn3d` stops if it finds `abundances.txt` or `Ye.txt`.

Some runs also use `recombrates.txt` for the recombination rate coefficients, e.g. the nebular test.

artistools also writes `gridcontributions.txt` for a kilonova model, but `sn3d` does not read that file.

The `tests/*_inputfiles` folders hold small models of each type: 1D spherical, 2D cylindrical, 3D Cartesian, 2D
spherical, and 3D spherical.

`artistools inputmodel describe` gives the mass, the velocity structure, and the abundances of a model.
