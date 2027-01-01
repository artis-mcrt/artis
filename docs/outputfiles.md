# Output files

A simulation uses two types of folder:

- The {term}`model folder` is the top-level folder. It holds the input files, the {term}`restart files <restart file>`,
  and the files of the whole simulation.
- A {term}`job folder` is a subfolder of the model folder. `sn3d` writes one job folder in each Slurm job. `sn3d` names
  the folder from the start {term}`timestep` of the job, e.g. `job_from_ts0000` for a new simulation and
  `job_from_ts0008` for a job that resumes at timestep 8. Rank 0 writes the name of the folder to the standard output,
  so the log of a Slurm job names its folder.

A model folder after two jobs has this layout:

```text
mymodel/                              the model folder
├── artis/                            the source code and the programs
├── input.txt, input-newrun.txt       the run parameters
├── model.txt, abundances.txt         the model of the ejecta
├── adata.txt, transitiondata.txt, phixsdata_v2.txt, compositiondata.txt
├── spec.out.zst, light_curve.out.zst, deposition.out.zst, ...
├── output_0-0.txt                    a symlink to the log of rank 0
├── packets/                          the packet files of the last requested timestep
├── job_from_ts0000/                  the job folder of the first job
│   ├── output_0-0.txt, output_1-0.txt, ...
│   └── estimators_allranks.out.zst
└── job_from_ts0008/                  the job folder of the second job
```

The model folder also holds the restart files `gridsave_ts*.tmp` and `packets_*_ts*.tmp`. A run with `VPKT_ON` adds
restart files of the virtual packets (see [The files of the whole simulation](#the-files-of-the-whole-simulation)).
`sn3d` keeps only the files of the last saved timestep, and they stay after the end of a run.

A build with libzstd writes each `.out` file zstd compressed, e.g. `spec.out.zst`, so that no separate compression
step is necessary. The logs, `input.txt`, and the restart files stay plain.
[artistools](https://github.com/artis-mcrt/artistools) reads both forms.

The first two sections of this page list the files. [The format of the files](#the-format-of-the-files) gives the
columns and the units of each file.

## The files of each job

Each job writes these files into its job folder:

- `output_n-t.txt`: a log file for each MPI {term}`rank` n and each thread t of that rank. A run without threads writes
  only the files of thread 0.
- the {term}`estimators <estimator>` of each cell at each timestep: the temperatures, the ionisation, and the heating
  and cooling rates. The option `WRITE_COMBINED_ALLRANK_OUT_FILES` selects one of two forms, and every {term}`preset`
  sets the option:
    - with the option, `sn3d` writes the text of all ranks into one combined file, `estimators_allranks.out`;
    - without the option, each rank writes its own file, `estimators_nnnn.out`. A rank that updates no cell writes
      no file.

    The option gives the same choice for the nlte and the radfield files, e.g. `nlte_allranks.out`.
    `scripts/combine_allrank_out_files.py` makes the combined files from the files of the ranks, and it keeps the
    files of the ranks unless you give `--rm`. Run the script with uv, e.g.
    `uv run artis/scripts/combine_allrank_out_files.py`.

## The files of the whole simulation

`sn3d` writes these files in the model folder after each complete timestep.

- `light_curve.out` and `spec.out` give the angle-averaged light curve and spectra.
  The [build options](exspec.md) select additional files for gamma rays and polarisation.
- `deposition.out` gives the radioactive energy deposition rate as a function of time. The Monte Carlo estimators give
  the deposited luminosities. This also applies with `PARTICLE_THERMALISATION_SCHEME` set to `INSTANTFULLDEPOSITION`.
  The particles then heat the cells at their analytic emission rates, and the gamma rays heat the cells at the rate of
  the Monte Carlo estimator. For a beta-plus decay, the `Qdot_ana_erg/s/g` column uses the energy Q_EC, which includes
  the annihilation of the positron.

At the last requested timestep, `sn3d` also writes these files.

- Each rank writes its Monte Carlo packets to `packets/packets00_nnnn.out`. The number `nnnn` gives the rank.
- The [emission and absorption files](#the-emission-and-absorption-files) give the flux for each atomic process.
- A 2D or a 3D input model gives [files for each direction bin](#the-direction-resolved-files).
- A run with `VPKT_ON` gives the [files of the virtual packets](#the-virtual-packet-files).
    - `vspecpol/vspecpol_nnnn.out` gives the spectrum for each observer direction with the Stokes parameters I, Q, and
      U.
    - `vpkt_grid/vpkt_grid_nnnn.out` gives the emission over the velocity grid if `vpkt.txt` selects that map.
    - With `VPKT_WRITE_CONTRIBS`, `vpackets/vpackets_nnnn.out` lists the events of real packets for which at least one
      virtual packet escapes.

If you extend a run, these four sets of files can still hold the results of the earlier job. Check the
[job status](running.md#a-simulation-in-several-jobs) before you [run `exspec`](exspec.md) or read the packets.

The model folder also holds the following files.

- `linelist.out`: the list of the atomic lines. The first row is a header that starts with "#" and names the
  columns:
    - the vacuum wavelength in Angstroms;
    - the atomic number;
    - the ion stage;
    - the upper level index;
    - the lower level index.

  The level indices start at 0 in each ion. Each later row is one line, in the order of the line index that the
  emission and absorption codes of the packets use. Only the first job of a simulation writes this file.
- the [reference tables](#the-reference-tables) of the setup, which rank 0 writes;
- `artis.pid`: the process id of rank 0 and the path of the model folder. `sn3d` and `exspec` stop when this file
  names a process that still runs on the same node and in the same folder. The test does not find a run on a different
  node. Each program removes the file at the end.
- `gridsave_ts*.tmp` and `packets_*_ts*.tmp`: restart files that hold the state at the start of a timestep, after its
  grid update. A later job continues from that timestep and propagates its packets. A run with `VPKT_ON` also
  writes `vspecpol_nnnn_ts*.tmp`. The velocity grid map adds `vpkt_grid_nnnn_ts*.tmp`, and `VPKT_WRITE_CONTRIBS`
  adds `vpackets_nnnn_ts*.tmp`. A resumed run reads all of them.

:::{warning}
A restart file must only be consistent with the binary that wrote it. A resumed run needs the same
`artisoptions.h` and the same source version as the run that wrote the files.
:::

## The format of the files

The following tables describe the text output. The restart files use a separate format.
The values of a row have a space between them. In this section, the times are in seconds, the
lengths in cm, the energies in erg, and the frequencies in Hz, unless a different unit is given.

### The light curves

`light_curve.out` has no header. From `sn3d`, it has one row for each timestep that is complete. From `exspec`, it has
one row for each timestep of the model:

| Column | Meaning |
| --- | --- |
| 1 | The midpoint of the timestep [days]. |
| 2 | The luminosity of the escaped r-packets in the rest frame [L_sun]. The time of a packet is its arrival time at the observer. |
| 3 | The luminosity of the escaped r-packets in the comoving frame [L_sun]. The time of a packet is its escape time t multiplied by sqrt(1 - (r/(c t))^2), without the light travel time. r is the distance of the escape position from the centre. |

You can also [calculate the luminosity in column 2 from the packet files](#luminosity-from-the-packet-files).

`gamma_light_curve.out` has the same columns for the escaped {term}`gamma packets <gamma packet>`. Only a run with
`KEEP_ESCAPED_GAMMAS` writes it.

### The spectra

`spec.out` has one header row, and then one row for each of the 1000 frequency bins. The bins have a logarithmic
spacing from `NU_MIN_R` to `NU_MAX_R`.

- The header row holds a 0, and then one midpoint [days] per timestep. `sn3d` writes the complete timesteps.
  `exspec` writes all timesteps, even for [a partial run](exspec.md).
- Each other row holds the middle frequency of a bin, and then the flux of each timestep.
- The flux is F_nu [erg/s/cm^2/Hz] for an observer at a distance of 1 Mpc. A packet goes into the timestep of its
  arrival time at the observer.
- The last timesteps of a run can lack the light of the packets that escape later (see
  [The time range](planning.md#the-time-range)).

The [light curve](#the-light-curves) includes escaped r-packets at all frequencies.
The spectrum includes only packets with `NU_MIN_R < nu_rf < NU_MAX_R`.
The luminosity from the spectrum can therefore be less than the value in column 2 of `light_curve.out`.

`gamma_spec.out` has the same layout for escaped gamma packets. Its frequency limits correspond to photon energies
of 0.05 and 4 MeV. Only a run with `KEEP_ESCAPED_GAMMAS` writes it.
`specpol.out` has the timestep columns three times in sequence, for the
Stokes parameters I, Q, and U. Only a run with `POL_ON` writes `specpol.out`, `emissionpol.out`, and
`absorptionpol.out`.

### The emission and absorption files

`emission.out` groups the flux of `spec.out` by `emissiontype`. `emissiontrue.out` groups it by `trueemissiontype`. For
example, a k-packet emits an r-packet. The r-packet then activates a macro atom that emits in a different line. The new
line sets `emissiontype`, but `trueemissiontype` still identifies the k-packet emission. An emission type of -9999000
gives no contribution to the corresponding emission file. The packet still contributes to `spec.out`.

`absorption.out` groups the flux of the escaped packets by the process and frequency of their last absorption.
Its columns therefore do not divide the flux of the same bin of `spec.out`.
The three files have no header, no frequency column, and no time column.

- The files have one row for each frequency bin and each timestep of the model. The rows of all timesteps of the
  first frequency bin come first, then the rows of the second bin. `timesteps.out` gives the number of timesteps.
  After a partial run, `sn3d` writes zeros for later timesteps. The files of `exspec` can hold a small flux in later
  timesteps, because a packet near an edge of the grid can arrive after its escape time.
- The unit of the values is the unit of `spec.out`.
- A column belongs to an ion. Its number, from 0, is the element index times the maximum ion count plus the ion
  index. The element index is the row of the element in `compositiondata.txt`, from 0. The ion index counts from the
  lowest ion stage of the element, from 0. The maximum ion count is the largest number of ion stages of one element.
- `emission.out` has a first group of ion columns for the bound-bound emission, a second group for the bound-free
  emission, and then one column for the free-free emission. A bound-free column belongs to the ion after the
  recombination. The process is the last emission of the packet.
  The free-free column also includes blackbody emission from k-packets.
- `emissiontrue.out` has the same columns. A k-packet emission sets the process. After non-thermal or collisional
  activation of a {term}`macro atom`, its first radiative emission sets the process. Later scatterings preserve it.
- `absorption.out` has one group of ion columns. A packet contributes when its last absorption has a line index.
  Both the escape frequency and the absorption frequency must lie inside the spectrum range.
  The absorption frequency selects the bin. The ion of the line selects the column.
- `emissionpol.out` and `absorptionpol.out` hold, for each frequency bin, the rows of Stokes I for all timesteps,
  then the rows of Stokes Q, and then the rows of Stokes U.

### The direction-resolved files

The `speclc_angle_res` folder holds one file of each type for each of the 100 direction bins, e.g.
`spec_res_00.out` to `spec_res_99.out`. The types are:

- `light_curve_res`;
- `spec_res`;
- `emission_res`;
- `emissiontrue_res`;
- `absorption_res`.

A run with `POL_ON` adds `specpol_res`, `emissionpol_res`, and `absorptionpol_res`. Each file has the layout of the
file for all directions. For example, read `speclc_angle_res/spec_res_07.out` as `spec.out` to get the spectrum
of bin 7. With libzstd, the filename ends in `.out.zst`.

Each bin covers one hundredth of the full solid angle. ARTIS multiplies its flux and luminosity by 100.
The mean of the 100 spectra gives the spectrum for all directions, to the precision of the files.
The gamma-ray files give only the result for all directions.

The number of a direction bin is 10 times its cos(theta) bin plus its phi bin. The polar angle theta is relative to
the z axis, and the cos(theta) bin 0 starts at cos(theta) = -1. The phi bins do not follow the azimuthal angle phi in
sequence. The bins 0 to 4 go from 2 pi down to pi, and the bins 5 to 9 go from 0 up to pi.

The [merge command](exspec.md#read-the-spectra-of-each-direction) writes `light_curve_res.out`, `spec_res.out`, and,
with `POL_ON`, `specpol_res.out` in the model folder. For each file type, it needs all 100 bins in the same form, either
plain or compressed. The merged file has the same form. It holds one block per direction bin in order from 0 to 99. Each
spectrum block starts with its own header and has 1000 frequency rows. For example, the eighth block holds bin 7. The
emission and absorption files stay separate for each bin.

### deposition.out

`deposition.out` has a header row that starts with `#` and names the columns. Then it has one row for each complete
timestep. A column with `Lsun` in its name is a luminosity [L_sun], and a column with `erg/s/g` is a power for each
gram of the model. Each power is the comoving energy for each second in the rest frame, also with
[USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) true.

`sn3d` leaves out the columns of a decay type that no nuclide of the model has:

- the columns of the electrons and of the beta-minus decay, i.e. the names with `elec` or `betaminus`;
- the columns of the alpha decay, i.e. the names with `alpha`;
- the columns of the spontaneous fission, i.e. the names with `spfission`.

For example, a type Ia supernova model with only the standard nuclides has none of these columns.

| Column | Meaning |
| --- | --- |
| `ts` | The timestep number. |
| `tmid_days`, `tmid_s` | The midpoint of the timestep in days and in seconds. |
| `total_dep_Lsun` | The deposition of the gamma rays, the positrons, the electrons, the alpha particles, and the fission fragments together. |
| `gammadep_Lsun` | The deposition of the gamma rays, from the paths of the packets. |
| `gammadep_discrete_Lsun` | The deposition of the gamma rays, from the absorption events of the packets. |
| `positrondep_Lsun`, `elecdep_Lsun`, `alphadep_Lsun` | The deposition of the positrons, the electrons, and the alpha particles, from the paths of the packets. |
| `positrondep_discrete_Lsun`, `elecdep_discrete_Lsun`, `alphadep_discrete_Lsun` | The deposition of the same particles, from the absorption events of the packets. |
| `spfission_dep_discrete_Lsun` | The deposition of the fission fragments. |
| `eps_gamma_Lsun`, `eps_elec_Lsun`, `eps_alpha_Lsun` | The emission of gamma-ray energy, and of the kinetic energy of the electrons and of the alpha particles, from the decays of the pellets. |
| `eps_positron_ana_Lsun`, `eps_elec_ana_Lsun`, `eps_alpha_ana_Lsun` | The emission of the kinetic energy of the positrons, the electrons, and the alpha particles, from the decay data and the abundances at the midpoint. |
| `eps_spfission_ana_Lsun` | The emission of the energy of the fission fragments, from the decay data and the abundances. |
| `eps_erg/s/g` | The emission of the pellets in gamma rays and in all particles. |
| `Qdot_betaminus_ana_erg/s/g`, `Qdotalpha_ana_erg/s/g`, `Qdotspfission_ana_erg/s/g` | The energy generation rate of one decay type, with the energy of the neutrinos, from the decay data and the abundances. |
| `Qdot_ana_erg/s/g` | The energy generation rate of all decay types, with the energy of the neutrinos. |

### The estimator files

An estimator file is free text. It has one block for each timestep and each model cell. The file of one rank,
`estimators_nnnn.out`, holds only the cells that the rank updates, and the combined file holds the cells of all
ranks. The first line of a block has pairs of a name and a value:

```text
timestep 0 modelgridindex 1 titeration 0 TR 17366.9 Te 17366.9 W 1 TJ 17366.9 grey_depth 667.454 thick 1 nne 2.05621e+08 Ye 0.434379 tdays    0.43
```

| Name | Meaning |
| --- | --- |
| `timestep`, `modelgridindex` | The timestep and the model cell, both from 0. |
| `titeration` | Always 0. |
| `TR`, `W` | The radiation temperature [K] and the dilution factor of the radiation field model. |
| `Te` | The electron temperature [K]. |
| `TJ` | The temperature [K] of a blackbody with the mean intensity of the cell. |
| `grey_depth` | The grey optical depth from the cell to the outer boundary. With [USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) true, it has the comoving density and is a factor $\gamma$ lower. |
| `thick` | 0 for a cell with the detailed opacities, 1 for a cell with the grey opacity treatment, and 2 for a cell that is thick only for the virtual packets. The value applies to the packets of this timestep. The temperatures and the populations of the block come from the treatment of the previous timestep. |
| `nne` | The number density of the free electrons [cm^-3]. |
| `Ye` | The electron fraction. |
| `tdays` | The midpoint of the timestep [days]. |

An empty cell has only the line `timestep <n> modelgridindex <n> EMPTYCELL`.

The other lines of a block start with a label. A line for an element has `Z=<atomic number>` and then pairs of an
ion stage and a value, e.g. `2: 4.685e+05`. A block has these lines only for the elements with a mass fraction
above zero in the cell:

| Label | Meaning |
| --- | --- |
| `populations` | The number density of each ion stage [cm^-3]. `SUM` is the number density of the element. Then each nuclide of the element has its number density, and `<element>_otherstable` is the density of the stable nuclides that `model.txt` does not give. |
| `gamma_R` | The photoionisation rate coefficient of each ion stage [1/s]. This line, `gamma_R_integral`, and `gamma_NT` have no value for the highest ion stage of the element. |
| `gamma_R_integral` | The same coefficient from the radiation field model, without the bound-free estimators. Only a run with `DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP` has this line. |
| `gamma_NT` | The non-thermal ionisation rate coefficient [1/s]. Only a run with an `NT_SCHEME` other than `NT_OFF` has this line. |
| `corrphotoionrenorm` | The renormalisation factor of the tabulated photoionisation coefficient of each ion stage. Only a run with `USE_LUT_PHOTOION` has this line. |
| `gammaestimator` | The ionisation rate of each ion stage, divided by the population of its ground level [1/s]. Only a run with `USE_LUT_PHOTOION` has this line. This line and `corrphotoionrenorm` hold only the ion stages with a photoionisation from the ground level, and they have no value for the highest ion stage. |
| `heating_bf`, `heating_coll`, `heating_ff`, `cooling_ff`, `cooling_fb`, `cooling_coll` | The heating and the cooling rate of each ion [erg/s/cm^3]. Only a run with `WRITE_ION_HEATING_COOLING_RATES` has these lines. A cell with no thermal balance in the grid update has none of them. This is a cell in an LTE timestep, a cell that used the grey opacity in the previous timestep, and each cell in the first timestep of a job. `heating_bf` and `cooling_fb` have no value for the highest ion stage. `heating_coll` also needs `COLLISIONAL_HEATING_FROM_LEVELPOPS`. |
| `emission_ana:` | The emission rate of the gamma rays and of each particle type [erg/s/cm^3], from the decay data and the abundances. The line holds no electrons, alpha particles, or fission fragments if no nuclide of the model has that decay. |
| `deposition:` | The deposition rate of the gamma rays and of each particle type [erg/s/cm^3], for the particle types of `emission_ana:`. The rate of the gamma rays comes from the packets of the previous timestep, and it is 0 in the first timestep of a new simulation. The same applies to the positrons, the electrons, and the alpha particles, but with `INSTANTFULLDEPOSITION` their rates are equal to those of `emission_ana:`. The rate of the fission fragments is always equal to that of `emission_ana:`. |
| `heating:` | The free-free, the bound-free, and the collisional heating rate, and the heating rate of the deposition [erg/s/cm^3]. `heating_dep/total_dep` is the fraction of the deposition that heats the gas. |
| `cooling:` | The free-free, the free-bound, the collisional, and the adiabatic cooling rate [erg/s/cm^3]. |

The number densities are those of the rest frame. With
[USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) true, they are comoving
densities, also in the nlte files. The number of particles in a cell is then the comoving density times $\gamma$ times
the volume in the rest frame.
[The frame of the density and of the time](methods.md#the-frame-of-the-density-and-of-the-time) defines the Lorentz
factor $\gamma$ of a cell. The rates in erg/s/cm^3 need no Lorentz factor. A rate coefficient in 1/s is then a rate for
each second of proper time.

A cell with no thermal balance in the grid update has the value 0 for each rate of `heating:` and `cooling:`. This is a
cell in an LTE timestep, a cell that used the grey opacity in the previous timestep, and each cell in the first timestep
of a new simulation. These zeros are placeholders, and the cell can have heating and cooling. The blocks of the first
timestep of a resumed job have no `heating:` line and no `cooling:` line. The job folder of the earlier job holds these
rates for that timestep.

### The nlte files

A run with no {term}`NLTE` levels writes no nlte file. An nlte file has a header row and then one row for each level of
the NLTE solution:

| Column | Meaning |
| --- | --- |
| `timestep`, `modelgridindex` | The timestep and the model cell, both from 0. |
| `Z`, `ionstage` | The atomic number and the ion stage. |
| `level` | The level index, from 0. The value -1 is the superlevel of the ion. |
| `n_LTE` | The number density of the level from the Boltzmann equation [cm^-3]. |
| `n_NLTE` | The number density of the level from the NLTE solution [cm^-3]. |
| `ion_popfrac` | `n_NLTE` divided by the number density of the ion. |

The {term}`LTE` timesteps write no rows. In the other timesteps, an element without an NLTE solution in a cell has no
rows for that cell:

- an element with no NLTE levels;
- an element with no mass in the cell;
- an element that fell back to LTE;
- each element of a cell that used the {term}`grey opacity` in the previous timestep.

### The radfield files

Only a run with `MULTIBIN_RADFIELD_FIRST_TIMESTEP` writes a radfield file. It has a header row and then one row for each
bin of the radiation field model. A cell in an LTE timestep, and a cell that used the grey opacity in the previous
timestep, have no rows, because they get no fit. The first timestep of each job also has no rows, because the grid
update of that timestep makes no fit.

| Column | Meaning |
| --- | --- |
| `timestep`, `modelgridindex` | The timestep and the model cell, both from 0. |
| `bin_num` | The bin index, from 0. The value -1 is the fit to the full spectrum. A value below -1 is a line with a detailed estimator. |
| `nu_lower`, `nu_upper` | The frequency limits of the bin. |
| `nuJ` | The integral of the frequency times the mean intensity over the bin [erg/s^2/cm^2/sr]. |
| `J` | The integral of the mean intensity over the bin [erg/s/cm^2/sr]. |
| `J_nu_avg` | `J` divided by the width of the bin [erg/s/cm^2/sr/Hz]. |
| `T_R`, `W` | The temperature [K] and the dilution factor of the diluted blackbody of the bin. The last bin has the electron temperature of the previous timestep as its `T_R`. If the `W` of a bin is above 10000, the code sets its `T_R` to 250000 K and calculates `W` again. If that `W` is also above 10000, the row has a `T_R` of -99 and a `W` of 0. A bin with no radiation has 0 in both columns. |

The row of the full spectrum (`bin_num` -1) holds 0 in `nu_lower`, in `nu_upper`, and in `J_nu_avg`. The row of a
line with a detailed estimator holds the frequency of the line in `nu_lower` and in `nu_upper`, and the estimator of
the line in `J_nu_avg`. Its other values are -1.

### The packet files

A packet file has a header row that starts with `#` and names the columns. Then it has one row for each packet of
the rank. A run without `KEEP_ESCAPED_GAMMAS` writes no rows for the escaped gamma packets.

| Column | Meaning |
| --- | --- |
| `number` | The number of the packet, which is unique only inside one rank. |
| `where` | The index of the propagation cell of the packet. `grid.out` gives the model cell. An empty propagation cell has no row in `grid.out`. |
| `type_id` | The type of the packet (see the table below). |
| `posx`, `posy`, `posz` | The position. |
| `dirx`, `diry`, `dirz` | The direction, as a unit vector. |
| `tdecay` | The decay time of the pellet. A packet of the initial energy of the cells holds the start time of the simulation, and no nuclide decays then. |
| `e_cmf`, `e_rf` | The energy in the comoving frame and in the rest frame. |
| `nu_cmf`, `nu_rf` | The frequency in the comoving frame and in the rest frame. For a pellet and for a packet of particles, `nu_cmf` holds the energy divided by the Planck constant, and `nu_rf` has no meaning. |
| `escape_type_id` | The type of the packet when it escaped, or 0. |
| `escape_time` | The time when the packet left the grid, or -1. |
| `emissiontype` | The process of the last emission (see below). |
| `trueemissiontype` | The emission process that selects the column of [`emissiontrue.out`](#the-emission-and-absorption-files). |
| `em_posx`, `em_posy`, `em_posz` | The position of the last emission. A scattering of an r-packet and the Compton scattering of a gamma packet also set the position and `em_time`. The position is `nan` for a pellet, and for a packet of particles from a pellet decay, which sets only `em_time`. |
| `absorption_type`, `absorption_freq` | The process of the last absorption (see below), and the rest-frame frequency of the last absorption of an r-packet. `absorption_freq` is 0 until an r-packet absorption sets it. |
| `nscatterings` | The number of electron scatterings since the last emission. An event in a cell with the grey opacity also adds one. |
| `em_time` | The time of the last emission, or of the last scattering. |
| `stokes_q`, `stokes_u` | The Stokes parameters Q/I and U/I. Only a run with `POL_ON` has these columns. |
| `originated_from_particlenotgamma` | 1 if the decay of the pellet made a particle, and 0 if it made a gamma ray. The initial energy of the cells also holds 0, and its `pellet_decaytype` is -1. |
| `trueem_posx`, `trueem_posy`, `trueem_posz`, `trueem_time` | The position and time of the emission that set `trueemissiontype`. A packet with no such emission holds `nan` in the position and -1 in the time. |
| `pellet_nucindex` | The nuclide of the pellet decay, as the index of `nuclides.out`, or -1 for the initial energy of the cells. |
| `pellet_decaytype` | The decay type of the pellet, as a value of the list below. The value -1 is the initial energy of the cells. |

The values of `pellet_decaytype`:

- 0: an alpha decay;
- 1: an electron capture;
- 2: a beta-plus decay;
- 3: a beta-minus decay;
- 5: a spontaneous fission.

With [SAMPLE_RPKT_EMISSION](options.md#sample_rpkt_emission), `sn3d` samples one r-packet emission per packet.
Each emission that sets `emissiontype` has the same probability.
A scattering preserves `emissiontype` and does not enter the sample.

| Extra column | Meaning |
| --- | --- |
| `nemissiontype_updates` | The number of emissions that set `emissiontype`. A value of 0 means that the packet has no sample. |
| `sampled_emissiontype` | The emission type of the sample. |
| `sampled_absorption_type`, `sampled_absorption_freq` | The type and frequency of the last absorption before that emission. |
| `sampled_em_posx`, `sampled_em_posy`, `sampled_em_posz`, `sampled_em_time` | The position and time of that emission. |

To estimate the number of emissions of each type, give each sample a weight of `nemissiontype_updates`.

The values of `type_id` and of `escape_type_id`:

| Value | Type |
| --- | --- |
| 0 | no type |
| 10 | gamma packet |
| 11 | r-packet |
| 12 | k-packet |
| 20 | energy of non-thermal leptons, before the code divides it between heating, ionisation, and excitation |
| 21, 22, 23 | electrons of a beta-minus decay, positrons of a beta-plus decay, and alpha particles, before the deposition |
| 24 | energy of alpha particles or fission fragments after the deposition |
| 32 | escaped packet |
| 100 | pellet |
| 120 | energy of a pellet that decayed before the start time of the simulation, or the initial energy of the cells. This type exists only inside the first timestep of a run with `INITIAL_PACKETS_ON`, so no packet file holds it. |

The values of `emissiontype` and of `trueemissiontype`:

- A value of 0 or more is the index of a line. The index counts the rows of `linelist.out` after its header, from 0.
- A negative value above -9999000 is a bound-free continuum. The index of the continuum in `bflist.out` is
  -1 - the value.
- -9999999 is free-free emission.
- -9999000 means that the packet has no process for this emission type.
  A {term}`thermalisation` with `RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY` sets both emission types to this value.
  With `THERMAL_EMISSION_AT_LINE_FREQUENCIES`, a thermal emission by a line sets both emission types to the index of
  the line.

The values of `absorption_type`:

| Value | Process |
| --- | --- |
| 0 or more | a line, with the same index as an emission type. A packet that had no absorption also holds 0. |
| -1 | free-free absorption |
| -2 | bound-free absorption |
| -3, -4, -5 | Compton scattering, photoelectric absorption, and pair production of a gamma ray |
| -7 | a pellet that decayed before the start time of the simulation, or the initial energy of the cells |
| -10 | a pellet decay to a particle |
| -11 | a bound-bound absorption in a binned opacity, which has no line index |

#### Luminosity from the packet files

Each `sn3d` rank samples the full energy of the model. To calculate the angle-averaged luminosity in the rest frame,
use all packet files.

1. Select the escaped r-packets (`type_id` 32 and `escape_type_id` 11).
2. Calculate the arrival time as `escape_time - (posx*dirx + posy*diry + posz*dirz) / c`.
   Here `c` is the speed of light for packet propagation (`CLIGHT_PROP`, in cm/s).
3. Sum `e_rf` over all ranks for each arrival bin. The file `timesteps.out` gives the bin starts and widths in days.
4. Divide each sum by the number of `sn3d` ranks and by the bin width in seconds.

The result is in erg/s. The value of `nprocs_exspec` in `input.txt` gives the number of `sn3d` ranks. Column 2 of
[the light curve](#the-light-curves) uses solar luminosities. ARTIS uses $L_\odot = 3.826 \times 10^{33}$ erg/s.

### The virtual packet files

Each rank writes its own files, and each file holds only the virtual packets of that rank. The types of file have
different normalisations:

- A `vspecpol` file holds the share of its rank, so the sum over the files of all ranks gives the result.
- A `vpkt_grid` file has no division by the rank count, and the packets of each rank hold the energy of the whole
  model. The mean over the files of all ranks therefore gives the result.
- The energies of a `vpackets` file have no division by the rank count either. Divide their sum over all ranks by
  the rank count.

`vspecpol_nnnn.out` has one block for each observer direction and each spectrum of that direction. The blocks of the
spectra of the first direction come first.

- The first row of a block holds a 0, and then the middle of each time bin [days], three times in sequence.
- Each other row holds the middle frequency of a bin. Then it holds the flux of each time bin for Stokes I, then for
  Stokes Q, and then for Stokes U.
- The flux has the unit of `spec.out`. The flux of a time bin is the mean over the part of the bin inside the time
  window of `vpkt.txt`.
- The time bins and the frequency bins have a logarithmic spacing. `VSPEC_TIMEBINS`, `VSPEC_TIMEMIN`,
  `VSPEC_TIMEMAX`, `VSPEC_NUBINS`, `VSPEC_NUMIN`, and `VSPEC_NUMAX` of `vpkt.h` set them.

`vpkt_grid_nnnn.out` has one block for each observer direction and each wavelength range of the map. A block has
one row for each cell of the velocity grid, which has `VGRID_NY` times `VGRID_NZ` cells. The block of the first
wavelength range of the first observer direction comes first. Each row holds the two velocity
coordinates of the cell [cm/s] in the plane at a right angle to the observer direction. Then it holds three sums
over the virtual packets, for Stokes I, Q, and U.

Each virtual packet adds its rest-frame energy [erg], multiplied by the probability per unit solid angle of the
direction to the observer and by exp(-tau). The values have no factor of 4 pi.

`vpackets_nnnn.out` has a header row that starts with `#`. Then it has one row for each event of a real packet
whose virtual packet escaped in one direction or more:

| Column | Meaning |
| --- | --- |
| `emissiontype`, `trueemissiontype`, `absorption_type`, `absorption_freq` | The values of the real packet, as in the packet files. |
| `dir<n>_t_arrive_d` | The arrival time [days] of the virtual packet of observer direction n, or -1 if it did not escape. |
| `dir<n>_nu_rf` | The rest-frame frequency of that virtual packet, or -1. |
| `dir<n>_e_rf_<m>` | The rest-frame energy of that virtual packet for spectrum m, multiplied by the probability per unit solid angle of the direction to the observer and by exp(-tau), or 0. |

### The reference tables

| File | Layout |
| --- | --- |
| `timesteps.out` | A header row, and then the timestep number, the start, the midpoint, and the width of each timestep [days]. |
| `grid.out` | The propagation cell index and the model cell index of each propagation cell that holds matter. |
| `modelgridrankassignments.out` | A header row, and then one row for each rank: the rank, its first model cell, its cell count, and its count of cells with matter. |
| `nuclides.out` | A header row, and then the nuclide index, the atomic number, and the mass number of each nuclide. |
| `gammalinelist.out` | A header row, and then one row for each gamma-ray line in the sequence of the energy. The columns are the line index, the nuclide index, the atomic number, and the mass number. Then come the index of the line in its nuclide, the energy [MeV], and the number of photons for each decay. |
| `bflist.out` | The number of bound-free continua, and then one row for each continuum. The first three columns are its index, the element index, and the ion index. Then come the lower level index and the level index of the upper ion. All of them start at 0. |

## Read a file without artistools

`zstdcat` writes the text of a `.zst` file to the standard output, e.g. `zstdcat spec.out.zst | head`. It writes a
plain file without a change, so the same command reads both forms. This Python script reads the spectra and the light
curve of the model folder with numpy (see [The spectra](#the-spectra) and [The light curves](#the-light-curves)). Put
it into the model folder as `read_spectra.py`:

```python
import subprocess

import numpy as np


def read_output_lines(filename: str) -> list[str]:
    return subprocess.run(["zstdcat", filename], capture_output=True, check=True, text=True).stdout.splitlines()


spec = np.loadtxt(read_output_lines("spec.out.zst"))
times_days = spec[0, 1:]  # the midpoint of each complete timestep
nu_hz = spec[1:, 0]  # the middle frequency of each bin
f_nu = spec[1:, 1:]  # F_nu [erg/s/cm^2/Hz] at 1 Mpc, with one column for each timestep

lightcurve = np.loadtxt(read_output_lines("light_curve.out.zst"), ndmin=2)  # 2D also for one timestep
lightcurve_times_days = lightcurve[:, 0]
luminosity_rest_frame_lsun = lightcurve[:, 1]
```

Run the script in the model folder with `python3 read_spectra.py`. For a build without libzstd, give the plain file
names, e.g. `spec.out`. The script needs the command `zstdcat` of the package `zstd`, also for a plain file. If your
Python has no numpy, run the script with uv, e.g. `uv run --with numpy read_spectra.py`.

## A new simulation removes the files of the previous one

At the top level of the model folder, a new simulation removes each file and folder whose name matches one of these
patterns:

- the restart files `gridsave*.tmp`, `packets*.tmp`, `vspecpol*.tmp`, `vpackets*.tmp`, and `vpkt_grid*.tmp`;
- `input.txt.tmp` and `input-newrun.txt.tmp`;
- `*.out` and `*.out.*`, also if the name starts with a dot, except the default Slurm output files `slurm-*.out`;
- `out.txt` and `out.txt.zst`;
- `output_n-t.txt` for each rank n and thread t, with the optional suffix `.zst`, `.gz`, or `.xz`;
- `exspec*.txt*`;
- `bflist.dat`, `ratecoeff.dat`, `line_list.txt`, and `syn_dir.txt`;
- `logfiles.tar*`;
- the job folders, e.g. `job_from_ts0000`, and the folders `inputcheck`, `packets`, `vspecpol`, `vpackets`, `vpkt_grid`,
  and `speclc_angle_res`;
- the job folders of older job scripts, which have the name of the Slurm job ID, e.g. `12411848.slurm`.

A personal file can match one of these patterns, e.g. `analysis.out.zst` or `exspec_notes.txt`. Move such a file out of
the model folder before you start a new simulation. A submission script such as `submit.slurm` stays.

A simulation is new when `simulation_continued_from_saved` or `timestep_start` is 0 in
[input.txt](inputfiles.md#inputtxt). `sn3d` removes the files at its start, before it reads the model and the atomic
data. A run that stops because of an error in the model or the atomic data also removes them. The log of the
[input check](running.md#check-the-input-before-a-job) shows if a job starts a new simulation.

For a symlink, `sn3d` removes the symlink and keeps the files of its target. If `sn3d` cannot remove a file or a folder,
the run stops. A new simulation also writes `input-newrun.txt` again with the content of `input.txt`.

`scripts/clean.sh` also removes the files that match `slurm-*.out`, `machine.file.*`, and `core.*`.

## Plotting and analysis

[Analyse the results](analysis.md) gives the [artistools](https://github.com/artis-mcrt/artistools) commands that read
these files. `artistools filterpackets` removes each packet except the escaped {term}`r-packets <r-packet>` from the
packet files, which makes the files smaller.
