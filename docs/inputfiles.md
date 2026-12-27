# Input files

Put these files in the {term}`model folder`. Keep the ARTIS source folder, or a symlink to it, in the model folder with
the name `artis`. The code looks for an input file in the model folder, then in `data/`, and then in `artis/data/`. It
thus finds the physics data that comes with the source, and you copy nothing (see [Atomic and model data](data.md)).

A build with libzstd also reads a text input file in zstd compressed form, e.g. `model.txt.zst`,
`transitiondata.txt.zst`, or `packets/packets00_0000.out.zst` for `exspec`. Within each folder, the plain file has
priority. Keep the active [run parameters](#inputtxt) in the plain file `input.txt`.

| File | Necessary | Content |
| --- | --- | --- |
| [input.txt](#inputtxt) | yes, or `input-newrun.txt` | the run-time parameters |
| [model.txt](#modeltxt) | yes | the grid, the densities, and the nuclide mass fractions |
| [abundances.txt](#abundancestxt) | required for format version 1 only | the element mass fractions of each cell |
| [compositiondata.txt](#compositiondatatxt) | yes | the elements, the ion stages, and the level counts of the run |
| [adata.txt](#adatatxt) | yes | the energy levels of each ion |
| [transitiondata.txt](#transitiondatatxt) | yes | the lines of each ion |
| [phixsdata_v2.txt or phixsdata.txt](#phixsdata_v2txt-and-phixsdatatxt) | one of them | the photoionisation cross-sections |
| [vpkt.txt](#vpkttxt) | with `VPKT_ON` | the observer directions of the virtual packets |
| [energydistribution.txt](#energydistributiontxt) | with `THERMAL_ENERGY_INPUT_FROM_FILES` | the energy of each model cell |
| [energyrate.txt](#energyratetxt) | with `THERMAL_ENERGY_INPUT_FROM_FILES` | the cumulative fraction of the cell energies that the model cells release by each time |
| [Ye.txt](#yetxt) | with `RPKT_GREY_TYPE = TANAKA2020_ELECTRONFRAC`, if a `model.txt` of format version 1 has no `Ye` column | the electron fraction of each cell |
| [recombrates.txt](#recombratestxt) | no | the recombination rate coefficients for the calibration |
| [autoion.txt](#autoiontxt) | no | the autoionisation rates |
| [gamma_*.txt](#the-gamma-ray-line-files) | for nine nuclides | the gamma-ray lines of each nuclide, which come with the source in `artis/data` |
| [the other files of `data/`](#the-physics-data-files-of-data) | the decay files in each run, each other file only with its option | the decay data, the tables of the non-thermal solver, the charge transfer fits, and the XCOM table, which come with the source in `artis/data` |

`sn3d` stops if it finds `abundances.txt` or `Ye.txt` with a model of [format version 2](#format-version-2).

In the layouts of this page, `<name>` is a value that you supply. Where this page says that a file can have comment
lines, `sn3d` ignores each blank line and each line whose first character that is not a space is `#`.

## input.txt

`input.txt` holds the run-time parameters. The format is positional: each line has a fixed meaning, and the unused
lines must stay. The file can have comment lines. `sn3d` ignores the text after the values of a line, so each line
can end with a comment. A space, a tab, or `#` must come between the last value and that text.

The file has 24 lines that are not comment lines. The line numbers of this table count only these lines, and they
start at 0:

| Line | Values | Meaning |
| --- | --- | --- |
| 0 | `pre_zseed` | The seed of the random number generator. A positive value is the seed. For zero or a negative value, `sn3d` makes a random seed. Reproducible results need a fixed seed, and a build with `REPRODUCIBLE=ON` stops without a positive value. |
| 1 | `ntimesteps` | The number of timesteps of the model. |
| 2 | `timestep_start timestep_finish` | The first timestep of this job, and the stop timestep. The job does not run the stop timestep. |
| 3 | `tmin_days tmax_days` | The start time and the end time of the model in days. |
| 16 | `simulation_continued_from_saved` | The value must be 0 or 1. 0 starts a new simulation. 1 continues from the restart files of a previous job. With `timestep_start` 0, the run is always a new simulation. |
| 18 | `num_lte_timesteps` | The number of timesteps at the start of the model that use LTE populations. The value must be 1 or more. |
| 19 | `optical_depth_is_thick num_grey_timesteps` | The condition for the grey opacity treatment of a cell (see below). |
| 21 | `nprocs_exspec` | The number of packet files that `exspec` reads, one for each `sn3d` rank. `sn3d` sets this line itself. |

`sn3d` does not use the other 16 lines, but they must stay. Start from `scripts/input-template.txt`, or see
[tests/classicmode_3d_inputfiles/input-newrun.txt](https://github.com/artis-mcrt/artis/blob/main/tests/classicmode_3d_inputfiles/input-newrun.txt)
for a complete example with a comment on every line.

The {term}`timesteps <timestep>`:

- `timestep_start` must be 0 or more, and it must be less than `ntimesteps`. `timestep_finish` must not be less than
  `timestep_start`, and it must not be more than `ntimesteps`.
- Give the number of timesteps as the stop value for the whole model. Long simulations run in several jobs, and the
  wall-time mechanism (`sn3d -w`) advances the start timestep at each restart and keeps the stop value.
- A smaller stop value makes the simulation stop earlier, e.g. to examine the partial results. The simulation continues
  only after you edit `input.txt`. The last {term}`restart files <restart file>` of such a run hold the start of its
  last timestep. The continuation job therefore propagates that timestep again and writes its spectra and light curves
  again.
- Give a job at least two timesteps. A job of one timestep writes no restart files (see
  [When sn3d writes the restart files](running.md#when-sn3d-writes-the-restart-files)).
- `tmin_days` must be more than 0 and less than `tmax_days`. The snapshot time of `model.txt` must not be after
  `tmin_days`.

The {term}`LTE` timesteps and the grey cells:

- With a value for `MULTIBIN_RADFIELD_FIRST_TIMESTEP`, `num_lte_timesteps` must not be larger than that value.
- With a nonzero `RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY`, `num_lte_timesteps` must be `ntimesteps` or larger.
- With the Spencer-Fano solver (`NT_SCHEME`), the first solution comes at the timestep `num_lte_timesteps` + 1.
- `sn3d` estimates the grey optical depth of each cell as its grey opacity, times its density, times the distance from
  the cell to the outer boundary of the model. A cell with a depth of `optical_depth_is_thick` or more gets the
  {term}`grey opacity` treatment. This applies to each timestep before the timestep `num_grey_timesteps`. The cell then
  uses LTE populations at the next timestep.
- An element with NLTE levels also uses LTE populations in a cell where T_e is `MINTEMP`.

At the start of a new simulation, `sn3d` writes the rank count and the standard comments to `input.txt`.
It saves a copy in `input-newrun.txt`. At each restart point, it updates only `input.txt`.

If the search for `input.txt` and `input.txt.zst` finds neither file, both programs look for a plain
`input-newrun.txt` in the model folder. If they find it, they restore it to `input.txt`. The search covers the same
folders as for the other input files, so they also find `data/input.txt.zst`.
The [input check](running.md#check-the-input-before-a-job) reads the same parameters without restoring the file.

## model.txt

`model.txt` holds the grid, the density of each cell, and the mass fractions of the nuclides.

Use artistools to write `model.txt` and `abundances.txt`, and do not write them by hand or with your own code.
[Make your own model](ownmodel.md) gives the procedure. Use the layouts below to read a file or to
examine an error message of `sn3d`.

The file has two format versions:

- Format version 1 has a header of numbers, and `sn3d` finds the coordinates of the grid from the first lines of the
  file. Such a file holds a 1D spherical, a 2D cylindrical, or a 3D Cartesian model. This section gives its layout.
  The element mass fractions of such a model are in `abundances.txt`.
- [Format version 2](#format-version-2) starts with the line `format_version 2` and has a header of keys. Such a
  file holds one of the same three types of model, or a 2D spherical or a 3D spherical model. Such a model has no
  `abundances.txt`, because `model.txt` also gives the element mass fractions.

`artistools inputmodel makeartismodel --format-version` converts a model between the two versions.

A 1D model of format version 1 has spherical shells:

```text
<number of cells>
<t_model in days>
#inputcellid vel_r_max_kmps logrho X_Fegroup X_Ni56 X_Co56 X_Fe52 X_Cr48
<one row for each cell>
```

A 2D model has a cylindrical grid:

```text
<number of cells in r> <number of cells in z>
<t_model in days>
<vmax in cm/s>
#inputcellid pos_rcyl_mid pos_z_mid rho X_Fegroup X_Ni56 X_Co56 X_Fe52 X_Cr48
<one row for each cell>
```

A 3D model has a Cartesian grid of cubes:

```text
<number of cells>
<t_model in days>
<vmax in cm/s>
#inputcellid pos_x_min pos_y_min pos_z_min rho X_Fegroup X_Ni56 X_Co56 X_Fe52 X_Cr48
<one row for each cell>
```

The lines before the cells:

- Each number of cells must be 1 or more.
- The file can have comment lines before the number of cells and before `t_model`.
- `t_model` is the snapshot time of the model, which must be above 0. The densities and the positions of the file
  apply at this time.
- `vmax` is the velocity of the outer boundary of the grid. Put this line directly after the line of `t_model`. A 1D
  model has no such line, and its `vmax` is the outer velocity of the last cell. `vmax` must be above 0 and
  less than the speed of light. Give the value in cm/s and without a unit.
- The corners of a 2D or a 3D grid move faster than `vmax`. The corner velocity is `vmax` times the square root of 2
  for a cylindrical grid, and `vmax` times the square root of 3 for a Cartesian grid. `sn3d` stops if that velocity
  is not less than the speed of light, unless the run has `FORCE_SPHERICAL_ESCAPE_SURFACE`. With that option, `sn3d`
  stops if a propagation cell that keeps its matter has a corner at the speed of light or faster.
- The number of cells of a 3D model must be a cube number, because the grid has the same number of cells on each axis.
- The header line names the columns. It is optional. The columns of the cell id, the 1D velocity, and the density
  must have the names and the column positions of the layouts above. The column `velocity_outer` is a second name for
  `vel_r_max_kmps`. The position columns are between the cell id and the density. `sn3d` accepts each name that
  starts with `pos_` for them, and it does not read the axis from the name.
- A file without a header line gets the columns of the layouts above. A row with two more values gets `X_Ni57` and
  `X_Co57` as the last two columns.

The columns of each cell:

| Column | Model | Meaning |
| --- | --- | --- |
| `#inputcellid` | all | The cell id. The ids start at 0 or at 1, and they increase by one for each cell. |
| `vel_r_max_kmps` | 1D | The velocity of the outer boundary of the shell [km/s]. Each value must be larger than the value of the cell before, and the first value must be above 0. |
| `logrho` | 1D | The base-10 logarithm of the density [g/cm^3] at `t_model`. A value of -90 or less gives an empty cell. |
| `pos_rcyl_mid`, `pos_z_mid` | 2D | The midpoint of the cell [cm] at `t_model`. |
| `pos_x_min`, `pos_y_min`, `pos_z_min` | 3D | The corner of the cell with the lowest coordinates [cm] at `t_model`. |
| `rho` | 2D, 3D | The density [g/cm^3] at `t_model`. A value of zero gives an empty cell. A negative value stops the run, and also a value that is too large for a 32-bit float. |
| `X_Fegroup` | all | The mass fraction of the iron-group elements. The value must not be above 1.001, which permits a rounding error. `sn3d` treats a negative value as it treats a negative `X_<nuclide>` value. |
| `X_<nuclide>` | all | The mass fraction of one nuclide at `t_model`, e.g. `X_Ni56`. The name has the element symbol and the mass number, and its case has no effect. `X_n1` is the mass fraction of the free neutrons. `sn3d` does not decay the free neutrons, thus it does not use this column, and the log names the column as ignored. Each other mass number after `n` gives nitrogen, e.g. `X_N14`. A nuclide without decay data in `sn3d` does not decay, and the log names each such nuclide. A mass number below the atomic number stops the run. Two columns that give the same nuclide also stop the run, e.g. `X_Ni56` and `X_ni56`. The value must be in the range from 0 to 1. `sn3d` sets a negative value above -1e-6 to 0, and a value at or below that limit stops the run. |
| `Ye` or `cellYe` | all | The electron fraction, which is the number of electrons per baryon. A file can have only one of these two columns. In neutral matter, it is equal to the number of protons per baryon. The grey opacity method `TANAKA2020_ELECTRONFRAC` needs a positive value in each cell with matter. |
| `q` | all | The trapped radiation energy per mass [erg/g] at `t_model`. The value must not be negative. |

More rules for the cells:

- A cell has one line or two lines. If the first cell line has a value for each column, each cell has one line. If
  not, each cell has two lines: the first line holds the cell id, the position, and the density, and the second line
  holds the other columns.
- The cells of a 2D model go through the r index first and then through the z index. The z midpoints start at the
  negative boundary. `sn3d` calculates the midpoint of each cell from `vmax` and `t_model`, and it stops if a value
  of the file differs by more than 0.1 percent.
- The cells of a 3D model go through the x index first, then the y index, and then the z index. The three position
  values of a row can have the sequence x, y, z or the sequence z, y, x. `sn3d` compares the positions in both
  sequences with the values that it calculates from `vmax` and `t_model`. If each sequence has a difference of more
  than half of a cell width, the log has a warning.
- `sn3d` finds the first cell id from the first cell of `model.txt`. `abundances.txt` and `Ye.txt` must use the same
  ids. The log messages always give the 0-based cell index.
- The value of the column `q` must already include the adiabatic losses before `t_model`. `INITIAL_PACKETS_ON` uses
  the column for the initial temperature and for the initial packets. With `INITIAL_PACKETS_ON = false` or with
  `THERMAL_ENERGY_INPUT_FROM_FILES = true`, the column has no effect, and the log gives a warning.
- `sn3d` does not use a column with a different name, and it writes a warning to the log. The column `tracercount` is
  an exception, because `sn3d` ignores it without a warning.

### Format version 2

A `model.txt` of format version 2 starts with the line `format_version 2`. Each axis has a list of cell edges.
This complete example describes a 3D spherical model at one day. It has eight cells, two of which contain matter.

```text
format_version 2
coordinates spherical3d
cells_per_axis 2 2 2
t_model_init_days 1.0
vel_r_edges_kmps 0 3000 6000
costheta_edges -1 0 1
phi_edges_radians 0 3.141592653589793 6.283185307179586
cell_line_count 2
columns inputcellid rho X_Fegroup X_Ni56 X_Fe_otherstable Ye
0 2e-10 1.0 0.7 0.3 0.489
7 1e-11 1.0 0.0 1.0 0.464
```

Cell 0 occupies the inner shell at negative z, with phi from 0 to pi.
Cell 7 occupies the outer shell at positive z, with phi from pi to 2 pi. Cells 1 to 6 are empty.

Give `rho` in g/cm³ at the snapshot time, including for a 1D model.
In cell 0, 70 percent of the mass is Ni56 and 30 percent is stable iron.
`X_Fegroup` gives the combined iron-group mass fraction for the opacity calculation.
Only `inputcellid` and `rho` are mandatory columns.
A cell also needs mass in an element with atomic data to contribute to the simulation.
See [The element mass fractions](#the-element-mass-fractions).

With the atomic data from the [model guide](ownmodel.md), `sn3d -c` reports that two of the eight cells contain matter.
The log gives a total input mass of 0.002476 solar masses.

The key `coordinates` gives the grid, and each grid has its own keys for the edges, in the sequence of its axes:

| `coordinates` | Keys of the cell edges | Grid |
| --- | --- | --- |
| `spherical1d` | `vel_r_edges_kmps` | Spherical shells. |
| `cylindrical2d` | `vel_rcyl_edges_kmps`, `vel_z_edges_kmps` | Cells in the cylindrical radius and in z, with rotational symmetry around the z axis. |
| `cartesian3d` | `vel_x_edges_kmps`, `vel_y_edges_kmps`, `vel_z_edges_kmps` | Cubes. |
| `spherical2d` | `vel_r_edges_kmps`, `costheta_edges` | Cells in the radius r and in cos(theta) of the polar angle theta, with rotational symmetry around the z axis. |
| `spherical3d` | `vel_r_edges_kmps`, `costheta_edges`, `phi_edges_radians` | Cells in r, in cos(theta), and in the azimuthal angle phi. |

The header:

- The first line of the file is `format_version 2`, with no comment line before it. A file with a different version
  number stops the run.
- Each header line after it holds a key and its values. A comment line can come between the header lines, and a
  header line can end with a comment that starts with `#`.
- The keys can come in any sequence, but the key `columns` is the last line of the header. Each key can occur one
  time.
- The keys `coordinates`, `t_model_init_days`, `columns`, and the edge keys of the coordinates are necessary. An edge
  key of different coordinates stops the run, e.g. `phi_edges_radians` in a `spherical2d` model.
- The key `cells_per_axis` is optional. It gives the number of cells on each axis, in the sequence of the axes of
  the table above, e.g. `cells_per_axis 5 4 4` for n_r = 5, n_costheta = 4, and n_phi = 4. Each number is an integer.
  `sn3d` stops if a number is different from the number that the list of edges of that axis gives.
- The key `mirror_plane` is optional, and its only value is `z=0`. It gives mirror symmetry in the plane z = 0, for
  a `cylindrical2d`, a `spherical2d`, or a `spherical3d` model. See [Mirror symmetry](#mirror-symmetry).
- The key `cell_line_count` is optional. It gives the number of the cell lines of the file, as one integer from 1 to
  the number of cells of the grid. `sn3d` stops if the file has a different number of cell lines. A file that lost
  lines at its end has more empty cells and no other sign of the loss. Only this key finds such a file. Thus write
  the key in each file.
- `sn3d` gives a warning in the log for a key that it does not know, and it does not use that key. Thus a later
  version of ARTIS can add a key, and an older `sn3d` still reads the file.
- Each list of edges has one value more than the number of cells on that axis, and it must have two or more values.
  Each value must be larger than the value before. A list of velocities must also increase after the conversion to
  cm/s. At the start time, each radial shell must be wider than 10 cm and wider than 1e-12 of its outer radius,
  which is the position tolerance of a cell boundary.
- A list of r, rcyl, or phi starts at 0. The last value of the list of the first axis is `vmax`. For the
  spherical coordinates, `vmax` must be less than the speed of light.
- A cylindrical or a Cartesian grid has equal steps on each axis. The Cartesian axes span -`vmax` to `vmax`.
  The cylindrical radius spans 0 to `vmax`. The cylindrical z axis spans -`vmax` to `vmax`, or 0 to `vmax` with
  [mirror symmetry](#mirror-symmetry). `sn3d` permits a difference of 1e-9 times `vmax` for each edge.
  The three lists of a Cartesian grid must have the same
  number of values. The rule of the corner velocity of format version 1 also applies.
- The values of `costheta_edges` are the cosines of the polar angles. The first value is exactly -1 at the -z axis,
  or exactly 0 at the mirror plane. The last value is exactly 1 at the +z axis. An edge at 0 is the plane z = 0.
- `sn3d` takes each value of `costheta_edges` between the first and the last as exactly 0 if its absolute value is
  1e-8 or less. An example is the result 6.1e-17 of `numpy.cos(numpy.pi / 2)`. The other rules of this list apply
  to the values after this change. `sn3d` stops if a changed value follows a value of 0.
- The last value of `phi_edges_radians` must be 2 pi. `sn3d` accepts a difference of 1e-8 and then uses the exact
  value.
- Each cell in cos(theta) must be wider than 1e-8, and each cell in phi must be wider than 1e-8 rad. A polar edge
  is a cone with the cosine of the edge. A cell at the z axis with this minimum width has its cone 1.4e-4 rad from
  the axis. Nearer to the axis, a cosine does not give the position of the cone to the position tolerance of a cell
  boundary.
- If a 3D spherical model has two or more cells in phi, each of them must be narrower than 3 pi / 2 by more than
  1e-8 rad. `sn3d` stops for a wider cell, because a packet near the z axis can change cell without end. Divide
  such a cell into two or more cells in phi. This limit does not apply to a model with one cell in phi. It also does not
  apply if [GRID_TYPE_OVERRIDE](options.md#grid_type_override) is `GridType::CARTESIAN3D`.
- Write each edge with sufficient digits to give the same number again, i.e. a maximum of 17 significant digits.
- theta is the angle from the +z axis. phi is the angle atan2(y, x) in the range from 0 to 2 pi. Thus
  x = r sin(theta) cos(phi), y = r sin(theta) sin(phi), and z = r cos(theta). A cell holds its lower edge of
  cos(theta), and the last polar cell also holds the +z axis. The centre is in the first polar cell.
- The key `columns` gives the column names. The first two names must be `inputcellid` and `rho`. A file of format
  version 2 has no position column, thus a column `vel_r_max_kmps`, `logrho`, or `pos_...` stops the run.

The cells:

- Each cell that is not empty has one line. A comment line or an empty line can come before each cell line.
- Each cell line must have one value for each name of the key `columns`. This also applies to the line of an empty
  cell. `sn3d` stops for a line with fewer values or with more values. It also stops for a value outside the limits
  of its column in the line of an empty cell, e.g. a negative mass fraction, although it stores no value of that cell.
- The cell id is the index of the cell in the grid of the edges, and the first index is 0. The index of the first axis
  changes fastest. For example, the cell of a 3D spherical model with the indices i_r, i_costheta, and i_phi has the id
  i_r + n_r * (i_costheta + n_costheta * i_phi). The index i_costheta counts from the -z axis. A Cartesian model has x
  as its first axis, and a cylindrical model has rcyl.
- The cell ids must increase through the file. A cell with no line is an empty cell. Thus the file needs a line only
  for a cell that is not empty, and it must have one cell line or more.
- `sn3d` calculates the number of cells as the product of the numbers of cells on the axes. `sn3d` stops if a cell id
  is equal to or larger than this number, or if the file has more cell lines than this number.
- The columns `rho`, `X_Fegroup`, `X_<nuclide>`, `Ye`, and `q` have the meaning of the table above. Each model of
  format version 2 holds `rho`, and no model holds `logrho`.
- Each column after `rho` is optional and has no fixed place. A nuclide with no column has the mass fraction 0, also
  `X_Ni56`, `X_Co56`, `X_Fe52`, and `X_Cr48`.
- A file with no column `X_Fegroup` gives each cell the value 0, and the log has a line for this. `sn3d` uses this
  mass fraction for the photoelectric opacity and the pair production opacity of the gamma rays, and for the grey
  opacity of `RPKT_GREY_TYPE = FEGROUP_APPROX`.

A 1D spherical, a 2D cylindrical, or a 3D Cartesian model gives the same grid in format version 1 and in format
version 2. The density of a 1D cell can differ in the last digits, because version 1 holds its logarithm.

For a 2D spherical or a 3D spherical model without [GRID_TYPE_OVERRIDE](options.md#grid_type_override), the propagation
grid has the cells of the model. A boundary of cos(theta) is a cone around the z axis, and a boundary of phi is a half
of a plane through the z axis. These boundaries have constant velocity coordinates, thus they do not move in the
homologous expansion. A ray through the centre enters the cell of its outgoing direction. A ray that misses the centre
crosses each angular boundary that it meets. `sn3d` stops if the outer radius of the first radial shell is not above 1e5
cm at the start time.

### Mirror symmetry

A `cylindrical2d`, `spherical2d`, or `spherical3d` model of format version 2 can have mirror symmetry in the plane
z = 0. The header then has the line `mirror_plane z=0`, and the file holds the cells with z >= 0:

- The list `vel_z_edges_kmps` of a cylindrical model has equal steps from 0 to `vmax`.
- The list `costheta_edges` of a spherical model goes from exactly 0 to exactly 1.
- `cells_per_axis` and the cell ids are of this half. The index of z of a cylindrical model and the index of
  cos(theta) of a spherical model start at the plane z = 0.

Each cell of the file is one model cell that fills its cell with z >= 0 and the mirror cell with z <= 0. Thus its
volume and its mass are two times the values of the half cell. The propagation grid has the cells of both halves,
and the two cells of a mirror pair have the same model cell. Thus the estimators of a model cell use the packets of
both cells, and the output files give the model cells of the file. With
[GRID_TYPE_OVERRIDE](options.md#grid_type_override), each Cartesian cell with z < 0 takes the model cell of its mirror
position.

Format version 1 has no mirror symmetry.

### The element mass fractions

This section applies to a `model.txt` of [format version 2](#format-version-2).

A model of format version 2 has no `abundances.txt`, and `sn3d` stops if that file is present. `sn3d` calculates the
mass fraction of each element from the columns of `model.txt`:

- It adds the columns `X_<nuclide>` of the isotopes of the element, e.g. `X_Ni56` and `X_Ni58`.
- It adds the column `X_<element>_otherstable`, e.g. `X_Ni_otherstable`. This optional column holds the mass fraction
  of the stable isotopes of the element that have no column of their own. An element can have one such column.

The rules of [abundances.txt](#abundancestxt) for the sum of the element mass fractions of a cell also apply here. A
negative value in an otherstable column has the same rule as a negative `X_<nuclide>` value. The mass fraction of an
element in `X_<element>_otherstable` does not decay, and `sn3d` puts no decay energy into it.

## abundances.txt

`abundances.txt` holds the mass fractions of the elements of each cell. These include the elements whose nuclide mass
fractions are not in `model.txt`. artistools writes this file together with [model.txt](#modeltxt). The file can have
comment lines. Only a model with a `model.txt` of format version 1 has this file. A `model.txt` of
[format version 2](#the-element-mass-fractions) gives the element mass fractions.

The file has one row for each cell of `model.txt`, also for an empty cell, in the same sequence:

```text
<cell id> <X of Z=1> <X of Z=2> <X of Z=3> ...
```

The values start at hydrogen and continue through the atomic numbers. A row can end after the last element that the
model needs. A value must not be negative. `sn3d` sets a negative value above -1e-6 to 0, and a value at or below
that limit stops the run.

`sn3d` uses the values without normalisation, so they must be true mass fractions. The sum of the values of a cell
can be less than 1. The sum includes each value of the cell, also the value of an element that is not in
`compositiondata.txt`. For a cell with a density above zero, a sum above 1 stops the run. `sn3d` permits an excess of
0.001 for the rounding of the values.

The mass fraction of an element must not be less than the sum of the mass fractions of its nuclides in `model.txt`.
`sn3d` permits a difference of 0.01 for the rounding of the values.
A cell with a density, but with no mass in the elements of `compositiondata.txt` that have ions, becomes an empty
cell. An element with `nions` 0 does not keep the cell. The log gets a warning that names the elements of that cell.

## compositiondata.txt

`compositiondata.txt` selects the elements, the ion stages, and the levels that the code reads from the atomic data
files. The file can have comment lines, and the code ignores the text to the right of a `#` character.

```text
<number of elements>
0
0
<Z> <nions> <lowest ion stage> <highest ion stage> <nlevelsmax> <abundance> <mass>
```

The number of elements must be 1 or more. The second value and the third value are unused and must be 0. Then the
file has one row for each element. Two rows with the same `Z` stop the run:

| Column | Meaning |
| --- | --- |
| `Z` | The atomic number, which must be in the range from 1 to 118. |
| `nions` | The number of ion stages, which must not be negative. With the value 0, the element has no ions, and the code keeps only its nuclide abundances. |
| lowest ion stage | The lowest ion stage of the run. The ion stage 1 is the neutral atom, so the value must be 1 or more. An element with `nions` 0 has no such rule. |
| highest ion stage | The highest ion stage of the run. The value must not be above `Z` + 1, which is the bare nucleus. For an element with ions, `nions` must be equal to the highest ion stage - the lowest ion stage + 1. An element with `nions` 0 has no such rules. |
| `nlevelsmax` | The maximum number of levels that the code reads for each ion of the element. A negative value reads every level. The value 0 stops the run for an element with ions. With `SINGLE_LEVEL_TOP_ION`, the highest ion stage keeps one level. |
| abundance | Unused. The value must be 0 or more. |
| mass | The mean mass of the stable nuclides of the element in atomic mass units. The value must be above 0. |

## adata.txt

`adata.txt` holds the energy levels. It has one block for each ion. The blocks of the ions that the run uses must have
the sequence of `compositiondata.txt`, with the ion stages of an element in increasing order. `sn3d` goes past the
blocks of other ions.

The header of a block:

```text
<Z> <ion stage> <number of levels> <ionisation energy in eV>
```

The ionisation energy must not be negative.

Then one row for each level:

```text
<level index> <energy in eV> <statistical weight> <number of transitions> <level name>
```

- The energy of a level is relative to the ground level of the ion.
- The statistical weight of each level that the run keeps must be above 0.
- `sn3d` reads the number of transitions, and it does not use it. The level name is optional, because `sn3d` does
  not read the text after the four values.
- Give the levels of an ion in the sequence of their energy. A level with an energy below the energy of the level
  before gives a warning in the log, and the run continues.
- An ion that the run keeps must have one level or more.

The level indices start at 0 or at 1, and they must increase by one for each level of an ion. `sn3d` finds the
first index from the first level of `adata.txt`. `transitiondata.txt` and `phixsdata_v2.txt` must use the same
numbering. `phixsdata.txt` always numbers the levels
from 1. The log messages always give the 0-based level index.

## transitiondata.txt

`transitiondata.txt` holds the lines. It has one block for each ion, in the same sequence as `adata.txt`.

The header of a block:

```text
<Z> <ion stage> <number of transitions>
```

The number of transitions can be 0, and it must not be negative.

Then one row for each transition:

```text
<lower level index> <upper level index> <A value in 1/s> <collision strength> <forbidden flag>
```

- The lower level index must be less than the upper level index.
- A collision strength of zero or above is the effective collision strength of the transition. The value zero gives
  a collisional rate of zero. If the collision strength is not available, the value is -1.0 for a permitted transition
  and -2.0 for a forbidden transition.
- The forbidden flag is 1 for a forbidden transition and 0 for a permitted transition.
- An A value must not be negative.
- The rows of a block can have no comment lines between them.

The code also accepts an older format of four columns, without the collision strength and the forbidden flag:

```text
<transition index> <lower level index> <upper level index> <A value in 1/s>
```

The code finds the format of each block from the number of columns in its first row.

## phixsdata_v2.txt and phixsdata.txt

These files hold the photoionisation cross-sections. A run needs one of them, and it can read both. A level must
then have its table in only one of the two files. `phixsdata_v2.txt`
has the same frequency grid for every table, and `phixsdata.txt` has an energy table for each level.
`phixsdata.txt` can have comment lines. `phixsdata_v2.txt` can have them only before the header line of a table and
before a target line, and not before the grid values or between the cross-section values.

`phixsdata_v2.txt` starts with the grid:

```text
<NPHIXSPOINTS>
<NPHIXSNUINCREMENT>
```

Both values must be above 0. Point number i of a table, from 0, has the frequency nu_edge (1 + i
`NPHIXSNUINCREMENT`), where nu_edge is the threshold frequency of the level.

Then each table of `phixsdata_v2.txt` has this layout:

```text
<Z> <upper ion stage> <upper level index> <lower ion stage> <lower level index> <threshold energy in eV>
<number of target levels>
<target level index> <probability>
<NPHIXSPOINTS cross-sections in megabarns>
```

- The lower level is the level that absorbs the photon. The upper ion stage must be the lower ion stage + 1.
- A list of target levels must have one target level or more.
- An upper level index of 0 or more gives one target level. The table then has no row with the number of target
  levels and no rows of target levels.
- A negative upper level index, e.g. -1, gives a list of target levels. The probabilities of the target levels must
  sum to 1 within 0.01, and each target level must occur only once. Each probability must be above 0.
- Each target level must be a level that the run keeps for the upper ion. A target above the level limit of
  `compositiondata.txt` stops the run. An upper ion with one level from `SINGLE_LEVEL_TOP_ION` is the exception.
- With non-thermal ionisation (`NT_SCHEME`), each ion below the highest ion stage of its element must have a table
  for one level or more.
- `sn3d` reads the threshold energy and does not use it. The threshold comes from the level energies of `adata.txt`.

Each table of `phixsdata.txt` has this layout:

```text
<Z> <upper ion stage> <upper level index> <lower ion stage> <lower level index> <number of points>
<energy above the threshold> <cross-section in megabarns>
```

- The second line occurs once for each point, and a table must have one point or more. The energy is in units of
  13.6 eV.
- The first energy must be 0, which is the threshold, and the energies must increase. `sn3d` uses the first
  cross-section at the threshold.
- The level indices of `phixsdata.txt` always start at 1.
- A cross-section must not be negative, in `phixsdata.txt` and in `phixsdata_v2.txt`.
- Each table must have the ground level of the upper ion as its only target level.
- `sn3d` interpolates each table onto a grid of 100 points with an increment of 0.1. If the run also reads
  `phixsdata_v2.txt`, the grid of that file applies. Above the last point of a table, the cross-section decreases
  with the third power of the frequency.

An ion with a table for an excited level must also have a table for its ground level.

## vpkt.txt

Required when virtual packets are enabled (`VPKT_ON` in `artisoptions.h`). The file sets the observer directions, the
number of spectra for each observer, and the ranges of time and wavelength. `artistools makevpktinput` writes the file
for a model. See
[tests/classicmode_3d_inputfiles/vpkt.txt](https://github.com/artis-mcrt/artis/blob/main/tests/classicmode_3d_inputfiles/vpkt.txt)
for an example.

`sn3d` reads the values in sequence, and each space or line break separates two values. The file can have no comment
lines.

| Sequence | Values | Meaning |
| --- | --- | --- |
| 1 | `nobsdirections` | The number of observer directions, which must be 1 or more. |
| 2 | one value for each direction | The cosine of the polar angle theta of each direction, from -1 to 1. |
| 3 | one value for each direction | The azimuthal angle phi of each direction in degrees. |
| 4 | flag, and optional values | With the flag 1, the number of spectra for each observer follows, and then one opacity value for each spectrum. The number must be 1 or more. With a different flag, each observer gets one spectrum with the full opacity. |
| 5 | `flag tmin_days tmax_days` | With the flag 1, the virtual packets must arrive between these two times in days. With a different flag, the range is from `VSPEC_TIMEMIN` to `VSPEC_TIMEMAX` of `vpkt.h`, but the two values must stay. |
| 6 | flag, and optional values | With the flag 1, the number of wavelength ranges follows, and then the lowest and the highest wavelength of each range in Angstroms. The number must be 1 or more. With a different flag, the range is from `VSPEC_NUMIN` to `VSPEC_NUMAX` of `vpkt.h`. |
| 7 | `flag optical_depth_is_thick_vpkt` | With the flag 1, a cell with a grey optical depth above this value sends no virtual packets. With a different flag, the value of `input.txt` applies, but the value must stay. The value that applies must be above 0. |
| 8 | `tau_max_vpkt` | The code stops a virtual packet when its optical depth is larger than this value in every spectrum. The value must be above 0. |
| 9 | flag | A value that is not 0 switches on the velocity grid map. |
| 10 | `tmin_grid_days tmax_grid_days` | Only with the velocity grid map: the time range of the map in days. |
| 11 | number, and the ranges | Only with the velocity grid map: the number of wavelength ranges of the map, and then the lowest and the highest wavelength of each range in Angstroms. The number must be 1 or more. |

The opacity value of a spectrum removes one part of the opacity along the path of the virtual packets:

| Value | Opacity of the spectrum |
| --- | --- |
| 0 | the full opacity. The first spectrum must have this value. |
| -1 | no line opacity |
| -2 | no bound-free opacity |
| -3 | no free-free opacity |
| -4 | no electron scattering opacity |
| a positive number Z | no line opacity of the element with the atomic number Z. A run with `VPKT_USE_BINNED_OPACITIES` cannot use this value. |

The ranges have limits. The time range of the spectra must be inside the range from `VSPEC_TIMEMIN` to `VSPEC_TIMEMAX`
and inside the time range of the model. The wavelength ranges of the spectra must be inside the range that the
frequencies `VSPEC_NUMAX` and `VSPEC_NUMIN` of `vpkt.h` give, which is 3500 to 10000 Angstroms. The ranges of the
velocity grid map must be inside the ranges of the spectra.

## energydistribution.txt

With `THERMAL_ENERGY_INPUT_FROM_FILES`, this file gives the energy of each model cell in erg. The file can have no
comment lines.

```text
<number of model cells>
<cell id> <energy [erg]>
```

The second line occurs once for each model cell. The cell ids are the ids of `model.txt`, also for a 2D or a 3D
model. The energy of a model cell goes to its propagation cells by volume. A model cell with no propagation cell,
e.g. a small inner shell of a 1D model on a 3D grid, keeps its energy out of the simulation, and the log gives that
energy. With `FORCE_SPHERICAL_ESCAPE_SURFACE`, the blanked share of a model cell also leaves the simulation. The run
stops for each of these errors:

- the first line does not give the number of model cells of `model.txt`;
- a cell id is outside the range of `model.txt`, or it has more than one row;
- an energy is negative or not finite;
- a model cell with no mass in `model.txt` or in the elements of `compositiondata.txt` has energy;
- the file has more data than the rows of the first line;
- the total energy is 0.

## energyrate.txt

With `THERMAL_ENERGY_INPUT_FROM_FILES`, this file gives the cumulative fraction F of the cell energies that the model
cells release by each time. The fraction is the same for all model cells. The file can have no comment lines.

```text
<number of rows>
<time [d]> <cumulative fraction released>
```

The second line occurs once for each row. Between two rows, F is linear in the time. Before the first row, F is 0,
so the fraction of the first row is a release at the time of that row. After the last row, F is 1.

- The times are times since the explosion in the rest frame, also with
  [USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) true.
- The times must be positive, and each time must be greater than the time of the previous row.
- The fractions must be in the range from 0 to 1, and each fraction must not be less than the previous fraction.
- The last fraction must be within 0.001 of 1. `sn3d` divides all fractions by the last fraction.
- The file must have no more data than the rows of the first line.

The pellets release the energy from tmin to tmax. With `INITIAL_PACKETS_ON`, they also release the energy before tmin.
Such a release becomes a blackbody r-packet at tmin, and it keeps the share tdecay / tmin of its energy, as for a decay
before tmin. The initial temperatures come only from the energy that the model cells release before the midpoint of the
first timestep, with any value of `INITIAL_PACKETS_ON`. The log gives a warning if the first row is after the snapshot
time of `model.txt`, because the table then has no release between these times.

## Ye.txt

An optional file with the electron fraction of the cells. It replaces the values of the `Ye` column of `model.txt`.
Only a model with a `model.txt` of format version 1 can have this file. `sn3d` stops if the file is present with a
`model.txt` of [format version 2](#format-version-2), because the column `Ye` of that `model.txt` gives the electron
fraction.

Each value must be in the range from 0 to 1, and `sn3d` accepts a value up to 1.001 for the rounding. With
`RPKT_GREY_TYPE = TANAKA2020_ELECTRONFRAC`, each cell with matter needs an electron fraction above 0 from this file or
from that column, or the run stops. The file can have no comment lines.

```text
<number of rows>
<cell id> <electron fraction>
```

The second line occurs once for each row. The cell ids are the ids of `model.txt`. The file can hold a subset of the
cells. The number of rows can be 0, and it must not be negative.

## recombrates.txt

An optional file with recombination rate coefficients. With this file, `sn3d` scales the photoionisation
cross-sections of each ion, so that its recombination rate coefficient at the temperature
`RECOMBCALIBRATION_T_ELEC` agrees with the file. The file can have comment lines.

The calibration has two limits, and the log gives the result for each ion:

- `sn3d` makes no calibration of an ion whose recombination rate coefficient from the atomic data is not positive.
- The calibration to `rrc_low_n` scales the cross-sections of all levels of the ion. `sn3d` skips this calibration if
  the necessary factor is below 0.05, or if it is 2.0 or more. It then still makes the calibration to the total rate
  coefficient.

The file has one block for each ion that it calibrates. An ion with no block gets no calibration:

```text
<Z> <upper ion stage> <number of rows>
<log10 of T_e in K> <rrc_low_n> <rrc_total>
```

- The upper ion stage is the ion stage that recombines.
- The number of rows can be 0, and it must not be negative.
- The second line occurs once for each row. `rrc_low_n` is the rate coefficient to the low-n levels, and `rrc_total`
  is the total rate coefficient, both in cm^3/s.
- `sn3d` uses the row at `RECOMBCALIBRATION_T_ELEC` when that temperature occurs in the table.
  Small differences from floating-point rounding count as the same temperature.
  Otherwise, it interpolates each rate coefficient between the nearest rows on each side of that temperature.
  A negative result disables that calibration. For an unavailable rate coefficient, give a negative value in each row
  that supplies the calibration. A negative value in only one of two rows can give a positive interpolated result.
- The rows of an ion that the run uses must include `RECOMBCALIBRATION_T_ELEC`, or temperatures on both sides of it.

## autoion.txt

An optional file with the autoionisation rates. The file can have comment lines. It has one row for each
transition:

```text
<Z> <upper ion stage> <upper level index> <lower ion stage> <lower level index> <A value in 1/s>
```

- The lower level is the level that autoionises. The upper level is the level of the ion that the transition makes.
  The upper ion stage must be higher than the lower ion stage.
- Put the transitions of each lower level on consecutive lines.
- `sn3d` finds the first level index of `autoion.txt` separately from `adata.txt`: the numbering starts at 0 if a
  level number in the file is 0, and at 1 otherwise.
- The autoionising levels of an ion must be one block of levels with no gap, and the block must end at the highest
  level of the ion.
- The autoionising levels of the file must all be {term}`NLTE` levels, or none of them must be an NLTE level.
- The A value must not be negative.

## The gamma-ray line files

The `data` folder of the repository holds the gamma-ray lines of many nuclides, but not of each nuclide. The file of a
nuclide has the name `gamma_<nuclide>.txt` with lower-case letters, e.g. `gamma_ni56.txt`. The file can have comment
lines.

```text
<number of lines>
<energy in MeV> <number of photons for each decay>
```

The number of lines must not be negative. The second line occurs once for each gamma-ray line. The energy and the
number of photons must not be negative. A nuclide without a file, but with a gamma-ray energy in its
decay data, gets one line at that energy. These nuclides are an exception, and the run stops when one of them is in
the run and has no file:

- Ni56 and Co56;
- Cr48 and V48;
- Ni57 and Co57;
- Sc44;
- Fe52 and Mn52.

## The physics data files of data

The `data` folder of the repository also holds the files of this section. A run needs no change of them.
[Atomic and model data](data.md#the-physics-data-of-the-repository) gives the source of each file. Each file can have
comment lines. The values of a row have a space between them, except in the Auger table. `sn3d` looks for each file in
the model folder first, so a copy in the model folder replaces the file of the repository.

### The decay data files

`sn3d` reads these four files in each run. The comment lines at the top of each file name its columns. In the first
three files, they also say how the values come from the source.

| File | Columns of a row |
| --- | --- |
| `betaminusdecays.txt` | A, Z, the Q value [MeV], the mean gamma-ray energy [MeV], the mean electron energy [MeV], the mean neutrino energy [MeV], and the mean life [s]. `sn3d` does not use the neutrino energy. |
| `alphadecays.txt` | A, Z, the branching ratio of the alpha decay, the branching ratio of the beta-minus decay, the half-life [s], the Q value of the alpha decay [MeV], the Q value of the beta-minus decay [MeV], the mean alpha energy [MeV], the mean gamma-ray energy [MeV], and the mean beta energy [MeV] |
| `fissiondecays.txt` | A, Z, the Q value [MeV], the gamma-ray energy [MeV], the kinetic energies of the two fragments [MeV], the masses of the two fragments, the atomic numbers of the two fragments, and the mean life [s]. `sn3d` uses A, Z, the two kinetic energies, and the mean life. |

- The energies are means for one decay of the parent nuclide, summed over its decay branches.
- `alphadecays.txt` must have a maximum of one row for each nuclide. For a nuclide that both files hold, `sn3d` keeps
  the mean life, the electron energy, and the gamma-ray energy of `betaminusdecays.txt`.
- A nuclide of `fissiondecays.txt` must not have decay data from a different source.

`fissionproducts_GEF_100keV.txt` gives the products of each spontaneous fission. It has one block for each parent
nuclide:

```text
<Z of the parent> <A of the parent>
<mean number of neutrons> <number of product rows> <mean Q value in MeV>
<A of the product> <Z of the product> <yield before the neutron emission> <yield>
```

The third line occurs once for each product, and the yields are in percent for each fission. `sn3d` uses the last yield
of each row. It stops if the yields of a parent that `fissiondecays.txt` holds do not sum to between 190 and 210
percent. That range is approximately two nuclei for each fission. `sn3d` takes the Q value from this file, and not from
`fissiondecays.txt`.

### The data files of the non-thermal solver

`sn3d` reads these files only with a value of [NT_SCHEME](options.md#nt_scheme) other than `NT_OFF`.

- `binding_energies_lotz1970.txt` and `electron_shell_occupancy.txt` have the same layout. The first row that is not
  a comment gives the number of subshells and the number of elements. Then one row for each element gives the atomic
  number and one value for each subshell, from K to Q1. The values are the binding energy in eV, or the number of
  electrons in the neutral atom. The rows must be in the sequence of the atomic number, from 1.
- `collion.txt` holds the fits of the impact ionisation cross-sections, and only the Spencer-Fano solver reads it.
  The first row gives the number of rows. Each later row is one shell of one ion:

  ```text
  <Z> <number of bound electrons> <n> <l> <ionisation potential in eV> <A> <B> <C> <D>
  ```

  The number of rows must agree with the first row. With u as the ratio of the electron energy to the ionisation
  potential I in eV, the cross-section in cm^2 is
  `1e-14 * (A (1 - 1/u) + B (1 - 1/u)^2 + C ln(u) + D ln(u) / u) / (u I^2)`. An ion with no row gets the formula of Lotz
  (1967), Z. Phys., 206, 205-211, doi:10.1007/BF01325928, with the subshells of the two files above. The log names each
  such ion.
- `auger-km1993-table2.txt` is table 2 of Kaastra & Mewe (1993), A&AS, 97, 443-482, bibcode 1993A&AS...97..443K, in the
  fixed-width layout of the publication. The Spencer-Fano solver reads it when
  [NT_MAX_AUGER_ELECTRONS](options.md#nt_max_auger_electrons) is above 0. Do not change the widths of the columns.

### chargetransfer.txt

`sn3d` reads this file only with [ENABLE_CHARGE_TRANSFER_REACTIONS](options.md#enable_charge_transfer_reactions). The
first row that is not a comment gives the number of reactions. Each later row is one reaction:

```text
<Z_acc> <ionstage_acc> <Z_don> <ionstage_don> <a> <b> <c> <d> <eexp> <tmin> <tmax> <autoreverse>
```

The acceptor ion takes an electron from the donor ion. The comment lines at the top of the file give the formula of the
rate coefficient, the meaning of each value, and the source of each reaction. The script `makeartischargetransferfile`
of [artisatomic](https://github.com/artis-mcrt/artisatomic) writes the file. Change the script and not the file.

### xcom_photoion_data.txt

`sn3d` reads this file only with [GAMMA_USE_XCOM_PHOTOION](options.md#gamma_use_xcom_photoion). Each row gives the
atomic number, the photon energy in MeV, and the photoelectric cross-section in barns for each atom. The file holds
the elements with the atomic numbers 1 to 100.
