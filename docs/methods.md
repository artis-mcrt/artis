# Methods and references

This page gives each method of ARTIS: a short description, the options that select it, and its reference. Use it when
you describe the method of your results. [How a simulation works](simulation.md) gives the sequence of the steps, and
[Compile-time options](options.md) describes each option in full. [The limits of the method](#the-limits-of-the-method)
lists the main approximations.

The log file of {term}`rank` 0 holds the git version and the options of a run (see [Running sn3d](running.md)).
`artistools describe <model folder>` gives the main options of a run together with their effect.

## The energy packets

Code: `packet.cc` and `decay.cc` (see [Code map](codemap.md)).

The radiation field is a set of indivisible energy packets. A packet changes its type when its energy changes its
form, and the code follows it until it escapes or the simulation ends. [How a simulation works](simulation.md) gives
the types of the packets.

Each rank divides the total energy available to its {term}`pellets <pellet>` by its number of packets.
The reference energy per pellet in the comoving frame is

$$
\varepsilon = \frac{1}{N_\mathrm{rank}} \sum_\mathrm{cells} V(t_\mathrm{min}) \, \rho(t_\mathrm{min}) \,
\left( e_\mathrm{decay} + q \right)
$$

- Every pellet starts with energy $\varepsilon$ when [UNIFORM_PELLET_ENERGIES](options.md#uniform_pellet_energies) is
  true.
- $N_\mathrm{rank}$ is the number of packets of the rank. Each rank samples the energy of the whole model.
- $V$ and $\rho$ are the volume and the density of a {term}`propagation cell`.
- $e_\mathrm{decay}$ is the decay energy per unit mass up to the end of the simulation. The interval starts
  at the model snapshot with [INITIAL_PACKETS_ON](options.md#initial_packets_on), or at the first timestep otherwise.
- $q$ is the `q` column of `model.txt`, multiplied by $t_\mathrm{model} / t_\mathrm{min}$ for the adiabatic loss. It is
  zero without [INITIAL_PACKETS_ON](options.md#initial_packets_on).

The code selects a cell in proportion to its energy. Within the cell it selects a decay chain or the initial energy
$q$ in proportion to each contribution. For a decay chain with uniform pellet energies, it samples the decay time
from the distribution of the chain within the interval. It normally samples successive exponential lifetimes from
the snapshot time until it obtains a decay in the interval. If the expected number of trials exceeds one million,
it inverts the cumulative probability of the chain instead.

- Options:
    - [NUM_PACKETS](options.md#num_packets) sets the number of packets of all ranks together.
    - [UNIFORM_PELLET_ENERGIES](options.md#uniform_pellet_energies) gives each pellet the same energy. With the value
      false, the decay times are uniform instead, and the energy of each pellet follows the decay power at its time.
    - [INITIAL_PACKETS_ON](options.md#initial_packets_on) adds the initial energy of the cells to the energy that the
      packets share. The number of packets stays the same.
- References: Lucy (2002), A&A, 384, 725-735, doi:10.1051/0004-6361:20011756 describes the packets. Sim (2007),
  MNRAS, 375, 154-162, doi:10.1111/j.1365-2966.2006.11271.x and Kromer & Sim (2009), MNRAS, 398, 1809-1826,
  doi:10.1111/j.1365-2966.2009.15256.x describe an early version of the code.

## The opacity of the r-packets

Code: `rpkt.cc` (see [Code map](codemap.md)).

An {term}`r-packet` moves until it reaches a line, a continuum absorption, or an electron scattering. The default mode
gives each line its own {term}`Sobolev <Sobolev approximation>` optical depth. The expansion of the ejecta shifts the
comoving frequency of the packet through the lines one after the other. The continuum opacity is the sum of the electron
scattering, the bound-free, and the free-free opacities.

The Sobolev optical depth of a line from the lower level $l$ to the upper level $u$ is:

$$
\tau_{lu} = \max\left[ 0, \; \left( B_{lu} n_l - B_{ul} n_u \right) \frac{hc}{4\pi} \, t \right]
$$

$B_{lu}$ and $B_{ul}$ are the Einstein coefficients, $n_l$ and $n_u$ are the level populations, and $t$ is the time at
which the packet reaches the line. An option replaces $t$ with the proper time $t / \gamma$ of the matter (see
[the frame of the density and of the time](#the-frame-of-the-density-and-of-the-time)). A packet samples an optical
depth $\tau_\mathrm{rnd} = -\ln \xi$ with $\xi$ a uniform random number in $(0, 1)$. The event occurs where the sum of
the line optical depths and of the continuum optical depth $\chi_\mathrm{cont} \, d$ reaches $\tau_\mathrm{rnd}$. The
distance $d$ is the path of the packet.

- Options:
    - [USE_RELATIVISTIC_DOPPLER_SHIFT](options.md#use_relativistic_doppler_shift) selects the full Doppler factor.
    - [USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) selects the comoving
      densities and the proper time of the matter.
    - [PHIXS_CLASSIC_NO_INTERPOLATION](options.md#phixs_classic_no_interpolation) takes the photoionisation cross
      section from the table point at or below the frequency. Without it, the code interpolates between two table
      points.
    - [DIPOLE](options.md#dipole) selects the direction of an electron scattering.
    - [NU_MIN_R](options.md#nu_min_r) and [NU_MAX_R](options.md#nu_max_r) set the frequency limits of the spectra. They
      also limit the frequency that a {term}`k-packet` samples from a Planck function, so they change the transport.
- The alternatives are the [binned opacities](#the-binned-opacities-and-the-thermalisation-probability) and the
  [grey opacity of a thick cell](#the-grey-opacity-of-a-thick-cell).

## The frame of the density and of the time

Code: `grid.cc` (see [Code map](codemap.md)).

The formulas of this page have the densities and the time $t$ of the rest frame. This is the method with
[USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) false, which each preset of
[Option presets](presets.md) has. With the value true, the code uses the comoving densities and the proper time of the
matter. Each model cell has one Lorentz factor from the volume average of $v^2$ in the cell:

$$
\gamma = \frac{1}{\sqrt{1 - \langle v^2 \rangle / c^2}}
$$

These quantities then change:

- Each mass density and each number density is a factor $\gamma$ lower. All opacities and rates use these densities.
- The Sobolev optical depth of a line has the time $t / \gamma$.
- The adiabatic cooling is $C_\mathrm{ad} = 3 p \gamma / t$.
- The time terms of the NLTE solver and of the thermal balance have the interval $\Delta t / \gamma$. The estimators
  of the radiation field keep $V \, \Delta t$, because this product has the same value in both frames.
- The decays have the time $(t - t_\mathrm{model}) / \gamma$ since the snapshot time.
- The collisional energy loss of the decay particles has the comoving density and the proper time.
- The gamma-ray optical depth of the `WOLLAEGER` and the `GUTTMAN` schemes has the comoving density and the Doppler
  factor.

The masses do not change, so the energy of the pellets keeps the density $\rho(t_\mathrm{min})$ of the rest frame.

The option needs [USE_RELATIVISTIC_DOPPLER_SHIFT](options.md#use_relativistic_doppler_shift) true. Without it, the
build stops.

- Reference for the velocity gradient of the Sobolev optical depth: Jeffery (1995), ApJ, 440, 810-814,
  doi:10.1086/175315.

## The macro atom and the k-packets

Code: `macroatom.cc` and `kpkt.cc` (see [Code map](codemap.md)).

A {term}`macro atom` makes internal radiative and collisional transitions between the levels and the ions. It stops when
it emits an r-packet or becomes a k-packet. Each type of absorption has its own result:

- In the default mode, an absorption in a line activates a macro atom.
- A bound-free absorption activates a macro atom with the probability $\min(1, \nu_\mathrm{edge} / \nu)$, where
  $\nu_\mathrm{edge}$ is the threshold frequency of the continuum. It makes a k-packet otherwise.
- A free-free absorption makes a k-packet.

A k-packet holds thermal energy. The code adds the
cooling rate of each process of the cell, and it samples one of them. That process converts the k-packet into
radiation or into a macro atom. The cooling processes are the free-free emission, the free-bound emission, the
collisional excitation, and the collisional ionisation.

A free-bound emission makes an r-packet. Its frequency follows the energy-weighted emissivity of the continuum:

$$
j(\nu) \propto \sigma_\mathrm{bf}(\nu) \, \nu^3 \exp\left( -\frac{h (\nu - \nu_\mathrm{edge})}{k T_e} \right)
$$

$\sigma_\mathrm{bf}$ is the photoionisation cross section, and the range is the range of its table. The code takes a
uniform random number $\xi$ in $[0, 1)$ and gives the frequency below which the integral of $j$ is $\xi$ times the
integral over the range. The two methods differ in how they calculate this integral.

- Without [FREEBOUND_NU_ANALYTIC_EMISSIVITY_INTEGRAL](options.md#freebound_nu_analytic_emissivity_integral), the
  code divides the range into `NPHIXSPOINTS` equal frequency bins. It selects a bin with numerical integrals of $j$,
  and it takes a uniform frequency inside the bin. The exponential has the frequency scale $k T_e / h$. Where a bin
  is wider than this scale, most of the emission is at the lower end of the bin, and a uniform frequency gives a
  mean photon energy that is too high.
- With the option, the code uses the form of $j$ in one interval of the table. The cross section is linear between
  two table points, or constant with [PHIXS_CLASSIC_NO_INTERPOLATION](options.md#phixs_classic_no_interpolation).
  For an interval with the lower end $\nu_\mathrm{low}$, let $t = h (\nu - \nu_\mathrm{low}) / k T_e$ and
  $a = h \nu_\mathrm{low} / k T_e$. Then:

  $$
  j \propto \exp\left( -\frac{h (\nu_\mathrm{low} - \nu_\mathrm{edge})}{k T_e} \right) q(t) \, e^{-t},
  \qquad q(t) = \left( \sigma_\mathrm{low} + \sigma' t \right) (a + t)^3
  $$

  $\sigma_\mathrm{low}$ is the cross section at $\nu_\mathrm{low}$, and $\sigma'$ is its slope in $t$. $q$ is a
  polynomial of degree 4, and each integral $\int_0^t t'^n e^{-t'} \, dt'$ is an elementary function, so the code
  needs no numerical integral. It adds the integrals of the table intervals in order of frequency to find the
  interval that holds $\xi$. Inside that interval, it solves

  $$
  \int_0^t q(t') \, e^{-t'} \, dt' = f \int_0^{t_\mathrm{step}} q(t') \, e^{-t'} \, dt'
  $$

  for $t$, where $f$ is the fraction of the integral of the interval that is below $\xi$, and $t_\mathrm{step}$ is
  the table step. The solver is Halley's method, which is Newton's method with a correction from the second
  derivative. The samples then follow $j$ at each $T_e$.

- Options:
    - [RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY](options.md#rpkt_boundbound_thermalisation_probability) replaces
      the macro atom for an absorption in a line when it has a value (see
      [the binned opacities](#the-binned-opacities-and-the-thermalisation-probability)). A bound-free absorption
      then still activates a macro atom. A k-packet does not: with a value of this option, each k-packet emits an
      r-packet directly from the thermal emission of the cell. The thermal balance has no term for this line
      thermalisation, so a nonzero value needs LTE timesteps only (`num_lte_timesteps` of `input.txt`).
    - [FREEBOUND_NU_ANALYTIC_EMISSIVITY_INTEGRAL](options.md#freebound_nu_analytic_emissivity_integral) selects
      the method for the frequency of a free-bound emission (see above).
- References: Lucy (2002), A&A, 384, 725-735, doi:10.1051/0004-6361:20011756 and Lucy (2003), A&A, 403, 261-275,
  doi:10.1051/0004-6361:20030357.

## The gas state

The grid update solves the state of each {term}`model grid cell` that contains matter: the electron temperature T_e, the
electron density, and the ion and level populations. Kromer & Sim (2009), MNRAS, 398, 1809-1826,
doi:10.1111/j.1365-2966.2009.15256.x describes the classic mode. Shingles et al. (2020), MNRAS, 492, 2029-2043,
doi:10.1093/mnras/stz3412 describes the mode with the non-LTE ({term}`NLTE`) populations. [Option presets](presets.md)
says which {term}`preset` selects which mode.

### The populations without NLTE levels

Code: `ltepop.cc` (see [Code map](codemap.md)).

The first update of a new run uses the Saha ionisation balance. The code also uses this balance in the first
`num_lte_timesteps` {term}`timesteps <timestep>` and after a timestep with {term}`grey opacity` in the cell.
In other updates, [FORCE_SAHA_ION_BALANCE](options.md#force_saha_ion_balance) selects the elements that keep the
Saha ionisation balance. For other elements without NLTE levels, the code balances ionisation against spontaneous
recombination between adjacent ion stages. Ionisation includes photoionisation, collisional ionisation, and
non-thermal ionisation when active. The levels within each ion have Boltzmann populations.

The `kilonova_lte` preset selects the Saha ionisation balance for all elements except strontium, yttrium, and
zirconium. Outside an LTE or grey update, it uses ionisation and recombination rates for these three elements.
It uses Boltzmann excitation at the electron temperature for every ion.

- Options:
    - [LTEPOP_EXCITATION_USE_TJ](options.md#ltepop_excitation_use_tj) selects the temperature of the Boltzmann
      factor.
    - [USE_LUT_PHOTOION](options.md#use_lut_photoion) selects the tabulated photoionisation coefficients.
    - [FORCE_SAHA_ION_BALANCE](options.md#force_saha_ion_balance) selects the Saha ionisation balance of an element.
    - [SINGLE_LEVEL_TOP_ION](options.md#single_level_top_ion) keeps one level for the highest ion stage of each
      element.
- Reference: the Boltzmann and the Saha relations are standard, e.g. Mihalas (1978), Stellar Atmospheres, 2nd ed.,
  W. H. Freeman, San Francisco.

### The NLTE populations

Code: `nltepop.cc` (see [Code map](codemap.md)).

The solver puts the radiative rates, the collisional rates, and the non-thermal ionisation and excitation rates of all
the levels of all the ions of an element into one rate matrix. The solution of the statistical equilibrium gives the
level populations $n_i$:

$$
\sum_{j \neq i} n_j R_{ji} - n_i \sum_{j \neq i} R_{ij} = 0
$$

$R_{ij}$ is the total rate for one particle from level $i$ to level $j$. With the LU decomposition, the condition
$\sum_i n_i = n_\mathrm{element}$ replaces the first equation of the set. The GTH state elimination
([NLTE_USE_GTH_SOLVER](options.md#nlte_use_gth_solver)) solves the full set and then scales the populations to this sum.

Each ion has a ground level and a number of excited levels in full NLTE. An ion with more levels above them also has one
{term}`superlevel` for those levels. An autoionising level is not in the superlevel, and it keeps its own row in the
matrix. The cell repeats the solutions of the populations, of T_e, and of the non-thermal electrons until the changes of
T_e and of the electron density are at or below a tolerance. With
[NLTE_TE_NNE_USE_ANDERSON_ACCEL](options.md#nlte_te_nne_use_anderson_accel) or
[ENABLE_CHARGE_TRANSFER_REACTIONS](options.md#enable_charge_transfer_reactions), the iteration also tests the change of
the populations of the significant ions. With the acceleration, it also needs an estimate of the remaining error at or
below the tolerance.

The usual limit is [NLTE_TE_NNE_MAXITER](options.md#nlte_te_nne_maxiter) + 1 passes. With the Spencer-Fano solver and
[COLLISIONAL_HEATING_FROM_LEVELPOPS](options.md#collisional_heating_from_levelpops), a new fallback to {term}`LTE`
in the last pass permits another pass, and so does an element that leaves the fallback. The solver then makes the
list of non-thermal excitations again, because the list holds no transition of an element in the fallback. The number
of extra passes cannot exceed the number of elements. If the solution fails to converge by the final pass, the cell
keeps that solution and the rank logs `failed to converge`.

From the timestep of [NLTE_TIME_DEPENDENT_FIRST_TIMESTEP](options.md#nlte_time_dependent_first_timestep), the
equations of the ion populations have a time term. The ion populations are then not in a statistical equilibrium,
but the level populations inside each ion are. The equation of the ground level of each ion, except the lowest ion,
becomes:

$$
\sum_{j \neq g} n_j R_{jg} - n_g \sum_{j \neq g} R_{gj} - \frac{n_\mathrm{ion}}{\Delta t}
= -\frac{n_\mathrm{ion}^\mathrm{old}}{\Delta t}
$$

$n_\mathrm{ion}$ is the number density of the ion. To obtain $n_\mathrm{ion}^\mathrm{old}$, the solver first
normalises the previous ion fractions over the ion stages in the current matrix. It multiplies each fraction by the
current number density of the element. This accounts for expansion and changes in abundance between the two grid
updates. $\Delta t$ is the time between these updates. The transitions within an ion cancel in the sum over
its levels. The sum gives the backward Euler step for that ion.

The time term needs a complete NLTE solution of the cell from the previous timestep. The solver omits the term after
an LTE update, a grey update, or a fallback to LTE. It always omits the term for an element with a prescribed Saha
balance. The solver also omits it for an element with zero previous population in all its retained ion stages.
A new decay daughter can meet this condition.

If the solution of an element fails, the solver removes one ion and solves again, or the element falls back to
LTE. The log of the rank has a warning for each fallback to LTE.

- Options:
    - [ION_NLEVELS_EXCITED_NLTE](options.md#ion_nlevels_excited_nlte) sets the number of the excited levels in full
      NLTE.
    - [NLEVELS_ADD_MISSING_COLLISIONAL_TRANSITIONS](options.md#nlevels_add_missing_collisional_transitions) adds
      collisional transitions where the data has none.
    - [NLTE_USE_GTH_SOLVER](options.md#nlte_use_gth_solver) selects the Grassmann-Taksar-Heyman state elimination
      in place of the lower-upper (LU) decomposition. An element that
      [FORCE_SAHA_ION_BALANCE](options.md#force_saha_ion_balance) selects, and a solution with the time term, always
      use the LU decomposition.
    - [NLTE_TE_NNE_MAXITER](options.md#nlte_te_nne_maxiter), [NLTE_TE_NNE_RELTOL](options.md#nlte_te_nne_reltol),
      and [NLTE_TE_NNE_USE_ANDERSON_ACCEL](options.md#nlte_te_nne_use_anderson_accel) control the iteration of
      the cell.
    - [STRICT_POPULATION_CHECKING](options.md#strict_population_checking) and
      [NLTE_LIMIT_ION_STAGES_MAX_LEVELPOP_OVER_ELEMENTPOP_REMOVE_ION](options.md#nlte_limit_ion_stages_max_levelpop_over_elementpop_remove_ion)
      control the test of a solution and the removal of an ion.
    - [NLTE_TIME_DEPENDENT_FIRST_TIMESTEP](options.md#nlte_time_dependent_first_timestep) adds a time term to the
      ionisation balance and to the thermal balance.
    - [ENABLE_CHARGE_TRANSFER_REACTIONS](options.md#enable_charge_transfer_reactions) adds the charge transfer
      reactions.
- References:
    - the solver: Shingles et al. (2020), MNRAS, 492, 2029-2043, section 2.3, doi:10.1093/mnras/stz3412;
    - the state elimination: Grassmann, Taksar & Heyman (1985), Operations Research, 33, 1107-1116,
      doi:10.1287/opre.33.5.1107;
    - the acceleration of the iteration: Anderson (1965), Journal of the ACM, 12, 547-560,
      doi:10.1145/321296.321305;
    - the time term: Pognan, Jerkstrand & Grumer (2022), MNRAS, 510, 3806-3837, equations 8 and 17,
      doi:10.1093/mnras/stab3674;
    - the fits of the charge transfer rates: Kingdon & Ferland (1996), ApJS, 106, 205-211, doi:10.1086/192335,
      Arnaud & Rothenflug (1985), A&AS, 60, 425-457, bibcode 1985A&AS...60..425A, and Sterling & Stancil (2011), A&A,
      535, A117, doi:10.1051/0004-6361/201117584;
    - the estimate of the other charge transfer rates: Butler & Dalgarno (1980), ApJ, 241, 838-843,
      doi:10.1086/158395.

### The thermal balance

Code: `thermalbalance.cc` (see [Code map](codemap.md)).

The first timestep of a new simulation uses the initial temperature of each cell. Later LTE updates set $T_e$ to
the temperature of the mean intensity. A cell that used grey opacity in the previous timestep gets the same treatment.

The code calculates the initial temperature from the energy of the decays between the snapshot time of `model.txt`
and the midpoint of the first timestep. With [INITIAL_PACKETS_ON](options.md#initial_packets_on), it adds the energy
of the `q` column of `model.txt`. It takes all of that energy as radiation that stays in the cell. That radiation
loses energy to the expansion in proportion to 1/t. A decay at the time `t_decay` thus keeps the fraction
`t_decay / t_mid` of its energy at the midpoint `t_mid` of the first timestep. The `q` energy keeps the fraction
`t_model / t_mid`, where `t_model` is the snapshot time.

With [THERMAL_ENERGY_INPUT_FROM_FILES](options.md#thermal_energy_input_from_files), the input energy that the cell
releases before `t_mid` replaces both energies. A release at the time `t` keeps the fraction `t / t_mid` of its
energy.

For each other cell, the code solves the following equation for the electron temperature T_e.

$$
H_\mathrm{bf} + H_\mathrm{ff} + H_\mathrm{coll} + H_\mathrm{dep} =
C_\mathrm{ff} + C_\mathrm{fb} + C_\mathrm{coll} + C_\mathrm{ad} + C_\mathrm{time}
$$

One grid update can include several iterations of the temperature and population calculation. In each iteration,
the temperature solver limits its result to between half and twice the value of T_e at the start of that iteration.

The heating rates $H$ are the bound-free heating, the free-free heating, the collisional heating, and the
non-thermal heating. The collisional heating holds the collisional de-excitation and the collisional (three-body)
recombination. The non-thermal heating is:

$$
H_\mathrm{dep} = f_\mathrm{heat} \, D_\mathrm{lepton} + D_\mathrm{alpha} + D_\mathrm{fission}
$$

$D$ is a deposition rate density. The gamma-ray part comes from the Monte Carlo estimators of the previous timestep.
The fission part is always the analytic emission rate of the current timestep. With `INSTANTFULLDEPOSITION` of
[PARTICLE_THERMALISATION_SCHEME](options.md#particle_thermalisation_scheme), the positron, electron, and alpha parts
are also analytic. With the other schemes, they come from the estimators.

$f_\mathrm{heat}$ is the heating fraction of the non-thermal solution. It
includes the excitation energy of the transitions outside the stored list
([MAX_NT_EXCITATIONS_STORED](options.md#max_nt_excitations_stored)), which the packets convert to k-packets. With
[COLLISIONAL_HEATING_FROM_LEVELPOPS](options.md#collisional_heating_from_levelpops), the stored list holds no
transition of an element without NLTE levels, or of an element whose last NLTE solve in the cell fell back to
{term}`LTE`. The excitation energy of such an element is then also heating. With
[THERMAL_ENERGY_INPUT_FROM_FILES](options.md#thermal_energy_input_from_files), $H_\mathrm{dep}$ also contains the
release rate of the input energy. With
[USE_ION_BFHEATING_ESTIMATORS](options.md#use_ion_bfheating_estimators), a Monte Carlo {term}`estimator` corrects the
bound-free heating (see [the radiation field model](#the-radiation-field-model)). Without
[COLLISIONAL_HEATING_FROM_LEVELPOPS](options.md#collisional_heating_from_levelpops), the collisional heating comes
from a Monte Carlo estimator, which also holds the collisional recombination heating.

With [COLLISIONAL_HEATING_FROM_LEVELPOPS](options.md#collisional_heating_from_levelpops), the code calculates the
heating by the collisional (three-body) recombination to each level. This heating uses the population of each target
level of the upper ion. The code also calculates collisional heating for each line. A line with upper population $n_u$
usually gives $n_u C_{ul}\Delta E$ of heating per unit volume and time. $C_{ul}$ and $C_{lu}$ are the collisional rates
per atom. $\Delta E$ is the energy of the transition. For Boltzmann populations at $T_e$, this heating exactly cancels
the collisional excitation cooling $n_l C_{lu}\Delta E$.

With
[COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS](options.md#collisional_heating_two_level_macro_atom_for_boltzmann_levelpops),
the code uses a two-level macro atom for the heating of a line of some ions. These ions have no excited NLTE levels, or
their element fell back to {term}`LTE` in the last NLTE solve of the cell. The option needs
[LTEPOP_EXCITATION_USE_TJ](options.md#ltepop_excitation_use_tj) false, so that Boltzmann excitation uses $T_e$. It also
needs [RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY](options.md#rpkt_boundbound_thermalisation_probability) with no value.

The two-level macro atom gives the heating rate

$$
H_{ul} = \left[ n_l C_{lu} + \left( n_l B_{lu} - n_u B_{ul} \right) \beta J_\nu \right] \Delta E \,
\frac{C_{ul}}{\beta A_{ul} + C_{ul}}
$$

The first factor is the rate of the excitations of the upper level by collisions and by the net absorption of
radiation. The last factor is the probability of a collisional de-excitation, with the Einstein coefficient $A_{ul}$.
$\beta$ is the Sobolev escape probability $(1 - e^{-\tau_{lu}}) / \tau_{lu}$ of Kromer & Sim (2009), with
$\tau_{lu}$ at the middle of the timestep and $\beta = 1$ for $\tau_{lu} = 0$. $J_\nu$ is the mean intensity of the
radiation field model of the cell.

The line opacity and the collisional excitation cooling use the same Boltzmann populations. The net line cooling
is $n_l C_{lu}\Delta E-H_{ul}$. With $J_\nu=0$, radiation removes the fraction
$\beta A_{ul}/(\beta A_{ul}+C_{ul})$ of the excitation energy from collisions. With a Planck field at $T_e$, the net
line cooling is zero. The two-level approximation omits cascades through other levels and activation by ionisation
or recombination.

The cooling rates $C$ are the free-free, the free-bound, and the collisional cooling, and the adiabatic cooling of
the expansion. With the gas pressure $p = (n_\mathrm{ion} + n_e) \, k_\mathrm{B} T_e$ and a volume that grows as
$t^3$, the adiabatic cooling is $C_\mathrm{ad} = 3 p / t$.

From the timestep of [NLTE_TIME_DEPENDENT_FIRST_TIMESTEP](options.md#nlte_time_dependent_first_timestep),
the cooling also holds the change of the thermal energy of the gas in the timestep:

$$
C_\mathrm{time} = \frac{3}{2} k_\mathrm{B} \,
\frac{n_\mathrm{tot} \left( T_e - T_e^\mathrm{old} \right) + T_e^\mathrm{old} \left( n_e - n_e^\mathrm{old} \right)}{\Delta t}
$$

$n_\mathrm{tot}$ is $n_\mathrm{ion} + n_e$. The code calculates $n_e^\mathrm{old}$ from the previous ion fractions
and the current number density of each element. This term needs a complete NLTE solution of the cell from the
previous timestep.

The solver tests the difference between heating and cooling at [MINTEMP](options.md#mintemp) and
[MAXTEMP](options.md#maxtemp). If the difference has the same sign at both temperatures, the solver selects a limit
and logs a warning. It then applies the limit on the temperature change in one iteration.
See [warnings about the temperature limits](troubleshooting.md#warnings-of-the-temperature-limits).

- Options: [COLLISIONAL_HEATING_FROM_LEVELPOPS](options.md#collisional_heating_from_levelpops),
  [COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS](options.md#collisional_heating_two_level_macro_atom_for_boltzmann_levelpops),
  [BFCOOLING_USELEVELPOPNOTIONPOP](options.md#bfcooling_uselevelpopnotionpop),
  [USE_ION_BFHEATING_ESTIMATORS](options.md#use_ion_bfheating_estimators), and
  [WRITE_ION_HEATING_COOLING_RATES](options.md#write_ion_heating_cooling_rates).

## The radiation field model

Code: `radfield.cc` (see [Code map](codemap.md)).

The packets add to the estimators of the radiation field of each cell that they enter. The mean intensity of a cell
is:

$$
J = \frac{1}{4\pi \, V \, \Delta t \, N_\mathrm{ranks}} \sum_\mathrm{paths} \varepsilon_\mathrm{cmf} \, ds
$$

$V$ is the volume of the model grid cell at the midpoint of the timestep of the packets, and $\Delta t$ is the width
of that timestep. $\varepsilon_\mathrm{cmf}$ is the comoving energy of a packet, and $ds$ is the length of a path in
the cell. The sum holds the paths of all ranks. Each rank holds the energy of the whole model, so the code divides by
$N_\mathrm{ranks}$. The estimator of $\nu J$ has the additional factor $\nu_\mathrm{cmf}$ in the sum.

With [RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH](options.md#rpkt_estimators_use_comoving_path_length) true, $D \, ds$
replaces $ds$ in the path-length estimators of the r-packets, with the Doppler factor
$D = \nu_\mathrm{cmf} / \nu_\mathrm{rf}$. That product is the length of the path in the comoving frame. The product
$V \, \Delta t$ has the same value in both frames.

The option does not change the detailed line estimators. A packet that crosses a line adds
$c \, t \, \varepsilon_\mathrm{cmf} / \nu_\mathrm{cmf}$, with the same time $t$ as in the Sobolev optical depth. The
excitation rate then agrees with the number of absorptions of the packets.

Outside an LTE update, a cell that used detailed transport in the previous timestep gets a dilute blackbody fit.
The full spectrum gives the dilution factor W and the radiation temperature T_R. With the multibin model,
the code also fits a dilute blackbody to each frequency bin. In the last bin, the code sets the temperature to the
electron temperature of the cell and fits only the dilution factor. The slope of the spectrum in that bin can thus be
wrong, and the bound-free heating by its photons can be wrong by a factor of 100 or more. This heating is usually a
small part of the heating in a nebular model. In a photospheric model, it can change T_e by some percent.

The rates of the photoionisation and of the bound-free heating use these fits. The photoionisation rate of a
continuum with a detailed bound-free estimator is an exception (see the next section). The bound-free heating of
that continuum still uses the fits.

[USE_ION_BFHEATING_ESTIMATORS](options.md#use_ion_bfheating_estimators) is a second exception, and the classic preset
sets it. The packets then add to a Monte Carlo estimator of the bound-free heating of each ground continuum. The
code divides that estimator by the bound-free heating of the same continuum from the fits. It multiplies the
bound-free heating of each level from the fits by this ratio of the ground continuum with the nearest threshold. If
the heating from the fits is zero, the ratio becomes 1 and the log has a warning. The fits of the ratio are the new
fits of the grid update. With [USE_LUT_PHOTOION](options.md#use_lut_photoion), they are the fits before the grid
update. The ratio of a poor fit can be much too large for an excited level (see
[USE_ION_BFHEATING_ESTIMATORS](options.md#use_ion_bfheating_estimators)).

A cell in an LTE timestep, or a cell that used grey opacity in the previous timestep, gets no fit. The code then
sets T_R to the temperature of the mean intensity, and W to 1. In the first timestep of a new simulation, T_R is
the initial temperature of the cell (see [the thermal balance](#the-thermal-balance)).

- Options:
    - [MULTIBIN_RADFIELD_FIRST_TIMESTEP](options.md#multibin_radfield_first_timestep) sets the first timestep that
      reads the fits of the bins.
    - [RADFIELDBINCOUNT](options.md#radfieldbincount), [RADFIELDBINS_NU_MIN](options.md#radfieldbins_nu_min),
      [RADFIELDBINS_NU_MAX](options.md#radfieldbins_nu_max), and
      [RADFIELDBINS_T_E_SUPERBIN_NU_MAX](options.md#radfieldbins_t_e_superbin_nu_max) set the bins.
    - [DETAILED_LINE_ESTIMATORS_ON](options.md#detailed_line_estimators_on) stores the estimators of selected lines.
    - [RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH](options.md#rpkt_estimators_use_comoving_path_length) selects the
      comoving path length for the estimators.
- Reference: Shingles et al. (2020), MNRAS, 492, 2029-2043, section 2.2, doi:10.1093/mnras/stz3412.

## The photoionisation rates and the bound-free estimators

Code: `ratecoeff.cc` and `radfield.cc` (see [Code map](codemap.md)).

The photoionisation rate coefficient of a level comes from one of three sources:

- a table for a Planck radiation field, which the code multiplies by the dilution factor W and by the ratio of a Monte
  Carlo estimator to the blackbody rate ([USE_LUT_PHOTOION](options.md#use_lut_photoion));
- an integral of the cross section over the radiation field model of the cell;
- a detailed bound-free estimator, which the packets build for each selected continuum
  ([DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP](options.md#detailed_bf_estimators_first_timestep) and
  [DETAILED_BF_ESTIMATORS_LEVEL_SELECTED](options.md#detailed_bf_estimators_level_selected)).

The detailed estimator of a continuum is:

$$
\gamma_\mathrm{phot} = \frac{1}{h \, V \, \Delta t \, N_\mathrm{ranks}}
\sum_\mathrm{paths} \sigma_\mathrm{contr}(\nu_\mathrm{cmf}) \, \frac{\varepsilon_\mathrm{cmf}}{\nu_\mathrm{cmf}} \, ds
$$

$\sigma_\mathrm{contr}$ is the cross section of the continuum, multiplied by the probability of its target level and
by a factor for the stimulated recombination. The volume, the width, and $\varepsilon_\mathrm{cmf}$ are the same as
for the mean intensity.

If the {term}`model folder` holds `recombrates.txt`, the code calibrates the total recombination rate of an ion to that
file at the temperature [RECOMBCALIBRATION_T_ELEC](options.md#recombcalibration_t_elec).
[Input files](inputfiles.md#recombratestxt) gives the rules of the calibration, and the log gives the result for each
ion.

- Reference: Shingles et al. (2020), MNRAS, 492, 2029-2043, section 2.2, doi:10.1093/mnras/stz3412.

## The non-thermal electrons

Code: `nonthermal.cc` (see [Code map](codemap.md)).

The deposited energy of the gamma rays, of the positrons, and of the electrons makes fast leptons. These leptons
lose their energy to the heating, the ionisation, and the excitation of the gas. The
Spencer-Fano solver finds the energy spectrum $y(E)$ of these electrons on a uniform energy grid. The code solves the
integral form of the equation of Kozma & Fransson (1992), ApJ, 390, 602-621, doi:10.1086/171311, equation 7:

$$
\begin{aligned}
& L(E) \, y(E)
+ \sum_{\mathrm{exc}} n_l \int_E^{E + \epsilon_\mathrm{exc}} y(E') \, \sigma_\mathrm{exc}(E') \, dE' \\
& + \sum_{\mathrm{shells}} n_\mathrm{ion} \int_E^{E_\mathrm{max}} y(E')
\int_{\max(E' - E, \, I)}^{(E' + I)/2} \sigma_\mathrm{ion}(E', \epsilon) \, d\epsilon \, dE' \\
& - \sum_{\mathrm{shells}} n_\mathrm{ion} \int_{2E + I}^{E_\mathrm{max}} y(E')
\int_{E + I}^{(E' + I)/2} \sigma_\mathrm{ion}(E', \epsilon) \, d\epsilon \, dE'
= \int_E^{E_\mathrm{max}} S(E') \, dE'
\end{aligned}
$$

- $L(E)$ is the energy loss rate of a fast electron to the free thermal electrons.
- $\epsilon_\mathrm{exc}$ and $\sigma_\mathrm{exc}$ are the energy and the cross section of an excitation from a
  level with the population $n_l$.
- $I$ is the ionisation potential of a shell, and $\epsilon$ is the energy that an ionisation transfers.
- $\sigma_\mathrm{ion}(E', \epsilon)$ is the differential ionisation cross section.
- $S(E)$ is the source of electrons. It is constant over a narrow range at the top of the energy grid.

The first ionisation integral holds the primary electrons that fall below $E$. The second integral holds the secondary
electrons that start above $E$. An inner integral with a lower limit at or above its upper limit is zero. The code
writes the equation as an upper triangular matrix and solves it by back-substitution. Each row is the equation at one
grid energy, and each column holds the electrons of the grid interval above one grid energy. The code takes $L$,
$\sigma_\mathrm{exc}$, and the total cross section of each shell at the middle of the grid interval, and $y$ of a column
is at that energy. The spectrum gives the three fractions of the deposited energy, and the non-thermal ionisation and
excitation rates for the NLTE solver. With [SF_AUGER_CONTRIBUTION_ON](options.md#sf_auger_contribution_on), the equation
also has the source term of the Auger electrons. The work function approximation is the alternative. It gives ionisation
rates and no excitation rates, and the thermal balance then counts all of the deposited lepton energy as heat.

- Options:
    - [NT_SCHEME](options.md#nt_scheme) selects the {term}`Spencer-Fano solution`, the work function approximation, or
      no non-thermal ionisation. With no non-thermal ionisation, the run also has no non-thermal excitation, and all of
      the deposited lepton energy heats the gas.
    - [SF_RE_SOLVE_WITHIN_TIMESTEP_MIN_NNEPERION_FRACDIFF](options.md#sf_re_solve_within_timestep_min_nneperion_fracdiff)
      controls a new solution inside a timestep.
    - [NTEXCITATION_MAXNLEVELS_LOWER](options.md#ntexcitation_maxnlevels_lower),
      [NTEXCITATION_MAXNLEVELS_UPPER](options.md#ntexcitation_maxnlevels_upper), and
      [MAX_NT_EXCITATIONS_STORED](options.md#max_nt_excitations_stored) limit the excitation transitions.
    - [NT_USE_VALENCE_IONPOTENTIAL](options.md#nt_use_valence_ionpotential),
      [NT_MAX_AUGER_ELECTRONS](options.md#nt_max_auger_electrons), and
      [SF_AUGER_CONTRIBUTION_ON](options.md#sf_auger_contribution_on) control the ionisation potentials and the
      Auger electrons.
- References:
    - the equation: Spencer & Fano (1954), Phys. Rev., 93, 1172-1181, doi:10.1103/PhysRev.93.1172;
    - the application to supernovae: Kozma & Fransson (1992), ApJ, 390, 602-621, doi:10.1086/171311;
    - the solver of ARTIS and the Auger source term: Shingles et al. (2020), MNRAS, 492, 2029-2043, section 2.5,
      doi:10.1093/mnras/stz3412;
    - the work function approximation: Axelrod (1980), PhD thesis, University of California, Santa Cruz.

## The decays and the thermalisation of the particles

Code: `decay.cc` and `update_packets.cc` (see [Code map](codemap.md)).

The decay network holds the alpha decays, the beta-minus decays, the beta-plus decays, the electron captures, and
the spontaneous fission decays. The code gets the abundance of each nuclide at
each time from the solutions of the Bateman equation. The `data` folder of the repository holds the decay data and
the gamma-ray line tables of some nuclides. [Input files](inputfiles.md#the-gamma-ray-line-files) says which lines a
nuclide without a table gets. The decay particles deposit their energy in one of three ways:

- They deposit all of their energy at once.
- They stay in the gas of their cell and lose their energy over time, at a rate that depends on the density of the cell.
- With an analytic {term}`thermalisation` efficiency, a packet of particles deposits its energy at once with the
  probability of that efficiency. If not, the packet escapes and deposits nothing.

The fragments of a spontaneous fission are an exception. They always deposit all of their energy at once.

The deposited energy of the alpha particles and of the fission fragments is heat only. The packet becomes a
k-packet, and its energy does not go into the Spencer-Fano solution. The deposited energy of the electrons and of
the positrons goes to the non-thermal electrons (see [the non-thermal electrons](#the-non-thermal-electrons)).

- Options: [PARTICLE_THERMALISATION_SCHEME](options.md#particle_thermalisation_scheme) selects the method:
    - `INSTANTFULLDEPOSITION` deposits the energy at once.
    - `TIMEDEPENDENT` keeps the particles in the gas of their cell, and they lose their energy over time by collisions.
    - `TIMEDEPENDENT_WITH_ADIABATIC_LOSS` adds the adiabatic loss of the kinetic energy to the collisional loss. Only
      the collisional share of the lost energy heats the gas.
    - `TIMEDEPENDENT_WITH_ADIABATIC_LOSS_ULTRARELATIVISTICLIMIT` uses the rate E/t for the adiabatic loss. The
      `kilonova_lte` preset selects this value.
    - `TIMEDEPENDENTWITHGAMMAPRODUCTS` is the same as `TIMEDEPENDENT`, and it also gives this gradual energy loss to
      the electrons and the positrons that the interactions of the gamma rays make.
    - `BARNES` and `WOLLAEGER` use an analytic thermalisation efficiency.
- References:
    - the decays and the time-dependent thermalisation: Shingles et al. (2023), ApJL, 954, L41,
      doi:10.3847/2041-8213/acf29a;
    - the analytic efficiencies: Barnes, Kasen, Wu & Martínez-Pinedo (2016), ApJ, 829, 110,
      doi:10.3847/0004-637X/829/2/110 and Wollaeger, Korobkin, Fontes, Rosswog, Even, Fryer, Sollerman,
      Hungerford, van Rossum & Wollaber (2018), MNRAS, 478, 3298-3334, doi:10.1093/mnras/sty1018.

## An energy source from input files

Code: `energyinput.cc` (see [Code map](codemap.md)).

With [THERMAL_ENERGY_INPUT_FROM_FILES](options.md#thermal_energy_input_from_files), two input files replace the
decay energy. [energydistribution.txt](inputfiles.md#energydistributiontxt) gives the energy of each model cell, and
[energyrate.txt](inputfiles.md#energyratetxt) gives the cumulative fraction of that energy that the model cells
release by each time. Each pellet samples its propagation cell from these energies and its release time from that
fraction. At the release time, the pellet becomes a k-packet in its propagation cell, so all of the energy heats the
gas.

With [INITIAL_PACKETS_ON](options.md#initial_packets_on), the energy released before tmin seeds the cells at tmin.
No gamma ray and no particle comes from this source. The thermal balance adds the release rate of the timestep to
the heating. The nuclides of `model.txt` still decay and change the composition, but their decay energy goes into no
packet. The initial temperature of a cell comes from the input energy that the cell releases before the midpoint of
the first timestep, with the same expansion loss as for a decay.

## The gamma rays

Code: `gammapkt.cc` (see [Code map](codemap.md)).

A {term}`gamma packet` gives its energy to the gas by Compton scattering, by photoelectric absorption, or by pair
production. Every preset transports the gamma packets with frequency-dependent opacities. The alternatives are a grey
opacity and an analytic thermalisation efficiency. With that efficiency, a gamma packet deposits all of its energy at
once with the probability of the efficiency, and it escapes if not.

The frequency-dependent opacity of a gamma packet with the comoving frequency $\nu$ is the sum of three terms:

$$
\chi_\gamma = n_{e,\mathrm{tot}} \, \sigma_\mathrm{KN}(x) + \chi_\mathrm{pe} + \chi_\mathrm{pp},
\qquad x = \frac{h \nu}{m_e c^2}
$$

- $n_{e,\mathrm{tot}}$ is the number density of all the electrons, bound and free. $\sigma_\mathrm{KN}$ is the total
  Klein-Nishina cross section, and the code uses the Thomson cross section for $x < 0.01$.
- The photoelectric term $\chi_\mathrm{pe}$ and the pair production term $\chi_\mathrm{pp}$ use two species. The
  iron group has the mass fraction $X_\mathrm{Fe}$ of the `X_Fegroup` column of `model.txt`, with Z = 28 and A = 56.
  Silicon, with Z = 14 and A = 28, has the remaining mass:

  $$
  \chi_\mathrm{pe,pp} = \frac{\rho}{m_\mathrm{u}} \left[ \frac{X_\mathrm{Fe}}{56} \, \sigma_\mathrm{Fe}
  + \frac{1 - X_\mathrm{Fe}}{28} \, \sigma_\mathrm{Si} \right]
  $$

- With $E$ as the photon energy in units of 100 keV, the photoelectric cross sections are
  $\sigma_\mathrm{Si} = 1.16 \times 10^{-24} \, E^{-3.13}$ cm$^2$ and
  $\sigma_\mathrm{Fe} = 25.7 \times 10^{-24} \, E^{-3}$ cm$^2$. With
  [GAMMA_USE_XCOM_PHOTOION](options.md#gamma_use_xcom_photoion), the code interpolates the XCOM table of each element
  of the run instead.
- With $E$ as the photon energy in MeV, the pair production cross section is $Z^2 \times 10^{-27} \, g(E)$ cm$^2$. The
  factor $g$ is $0.10063 \, (E - 1.022)$ from the threshold at 1.022 MeV to 1.5 MeV, and $0.0481 + 0.301 \, (E - 1.5)$
  above 1.5 MeV.

Each interaction keeps the packet whole:

- After a Compton scattering that divides the photon energy by the factor $f$, the packet stays a gamma packet with
  the probability $1 / f$. If not, the packet holds the energy of the fast electron.
- After a pair production, the packet becomes a gamma packet at 511 keV with the probability 1.022 MeV divided by the
  photon energy. If not, it holds the kinetic energy of the pair.
- After a photoelectric absorption, the packet holds the energy of the fast electron.

With [GAMMA_USE_KAPPA_GREY](options.md#gamma_use_kappa_grey), the opacity is that value times the density, and each
interaction deposits the packet.

- Options:
    - [GAMMA_THERMALISATION_SCHEME](options.md#gamma_thermalisation_scheme) selects the transport or an analytic
      efficiency.
    - [GAMMA_USE_XCOM_PHOTOION](options.md#gamma_use_xcom_photoion) selects the XCOM table for the photoelectric
      absorption.
    - [GAMMA_USE_KAPPA_GREY](options.md#gamma_use_kappa_grey) selects a grey opacity.
    - [KEEP_ESCAPED_GAMMAS](options.md#keep_escaped_gammas) writes the gamma-ray light curve and spectrum.
- References:
    - the photoelectric power laws: Ambwani & Sutherland (1988), ApJ, 325, 820-827, eq. 2, doi:10.1086/166052, after
      Veigele (1973), Atomic Data and Nuclear Data Tables, 5, 51-111, doi:10.1016/S0092-640X(73)80015-4;
    - the pair production fit: Ambwani & Sutherland (1988), eq. 2, after Hubbell (1969), NSRDS-NBS 29, National Bureau
      of Standards, doi:10.6028/NBS.NSRDS.29. The code uses the coefficient 0.10063 below 1.5 MeV. The paper prints
      1.0063, which gives a step of a factor of ten between the two parts of the fit;
    - the analytic efficiencies: Barnes, Kasen, Wu & Martínez-Pinedo (2016), ApJ, 829, 110,
      doi:10.3847/0004-637X/829/2/110, Wollaeger, Korobkin, Fontes, Rosswog, Even, Fryer, Sollerman,
      Hungerford, van Rossum & Wollaber (2018), MNRAS, 478, 3298-3334, doi:10.1093/mnras/sty1018, and Guttman,
      Shenhar, Sarkar & Waxman (2024), MNRAS, 533, 994-1011,
      doi:10.1093/mnras/stae1795.

## The grey opacity of a thick cell

Code: `grid.cc` and `rpkt.cc` (see [Code map](codemap.md)).

`input.txt` holds an optical depth limit and a number of grey timesteps (see [Plan a simulation](planning.md)). In
these first timesteps, a cell with a grey optical depth to the outer boundary at or above the limit is thick. An
r-packet in a thick cell gets a grey opacity, and a k-packet there emits an r-packet from a Planck function.

The grey optical depth of a cell is

$$
\tau_\mathrm{grey} = \kappa_\mathrm{grey} \, \rho \, \left( r_\mathrm{max} - r \right)
$$

$\rho$ is the density of the cell, $r$ is its mean radius, and $r_\mathrm{max}$ is the outer radius of the model, all
at the midpoint of the timestep. [RPKT_GREY_TYPE](options.md#rpkt_grey_type) selects the opacity
$\kappa_\mathrm{grey}$:

- `FEGROUP_APPROX`: $0.1 \, (0.9 X + 0.1) / (0.9 \langle X \rangle + 0.1)$ cm$^2$/g. $X$ is the initial
  iron-group mass fraction of the cell, and $\langle X \rangle$ is the mean of the model.
- `TANAKA2020_ELECTRONFRAC`: a step function of the initial electron fraction {term}`Ye` of the cell, from table 1 of
  Tanaka, Kato, Gaigalas & Kawaguchi (2020), MNRAS, 496, 1369-1392, doi:10.1093/mnras/staa1576. A Ye of 0.10 or less
  gets 19.5 cm$^2$/g. The other values go from 32.2 cm$^2$/g for a Ye of 0.10 to 0.15 down to 0.96 cm$^2$/g for a Ye
  above 0.35.
- `JUST2022_TEMP_LANTHANIDEFRAC`: a function of the lanthanide mass fraction and of the radiation temperature of the
  cell, from Just, Kullmann, Goriely, Bauswein, Janka & Collins (2022), MNRAS, 510, 2820-2840,
  doi:10.1093/mnras/stab3327. The code calculates this opacity again at each timestep.

- Options: [RPKT_GREY_TYPE](options.md#rpkt_grey_type) selects the grey opacity.
- References: Tanaka, Kato, Gaigalas & Kawaguchi (2020) and Just, Kullmann, Goriely, Bauswein, Janka & Collins (2022)
  give the fits of two of the three types.

## The polarisation and the virtual packets

Code: `vpkt.cc` (see [Code map](codemap.md)).

With [POL_ON](options.md#pol_on), the code follows the Stokes parameters of the packets. With
[VPKT_ON](options.md#vpkt_on), it also sends {term}`virtual packets <virtual packet>` towards the observer directions of
`vpkt.txt` at an emission or a scattering event of a real packet. An event in a cell with the grey opacity sends none,
and `vpkt.txt` gives the range of the arrival times and the wavelength ranges of the events that send them. `vpkt.txt`
can also give a limit of the grey optical depth. A cell above that limit sends no virtual packet, also after the
timesteps of the grey opacity.

Each virtual packet adds its rest-frame energy to the spectrum of its direction with the weight `pn * exp(-tau)`.
`tau` is the optical depth from the event to the observer. `pn` is the probability for each unit of solid angle that
the event sends the packet in the observer direction:

- An emission is isotropic in the comoving frame, so `pn` is `1 / (4 pi)`.
- An electron scattering event has the dipole phase function, so `pn` is
  `3 / (16 pi) * (1 + mu^2 + (mu^2 - 1) * q)`. `mu` is the cosine of the scattering angle, and `q` is the Stokes
  parameter Q/I of the packet in the scattering plane.

The code multiplies `pn` by `(1 - v^2/c^2) / (1 - n.v/c)^2`. `n` is the observer direction, and `v` is the
velocity of the matter at the event. That factor transforms the solid angle from the comoving frame to the rest
frame. The virtual packet travels to the observer through the gas state and the opacities of the timestep of its event.
The code changes only the density with time. While the ejecta are optically thick, the opacity is too low along the
path of a virtual packet that needs several timesteps. The early flux of the virtual packets can thus be about 10 %
above the flux of the real packets. The code uses the factor for both values of
[USE_RELATIVISTIC_DOPPLER_SHIFT](options.md#use_relativistic_doppler_shift), because a real packet always gets the
exact aberration of its direction. The sum of the virtual packets gives the spectrum of each direction with less
noise than the real packets give.

- Options: [POL_ON](options.md#pol_on), [VPKT_ON](options.md#vpkt_on), and
  [VPKT_WRITE_CONTRIBS](options.md#vpkt_write_contribs).
- Reference: Bulla, Sim & Kromer (2015), MNRAS, 450, 967-981, doi:10.1093/mnras/stv657.

## The binned opacities and the thermalisation probability

Code: `rpkt.cc` and `vpkt.cc` (see [Code map](codemap.md)).

The binned opacities replace the line-by-line opacities with one opacity for each wavelength bin. Each line adds a
weight to the sum of its bin, and an option selects the weight from the Sobolev optical depth of the line. A
thermalisation probability for each bound-bound absorption can replace the macro atom. With that probability, the
packet is emitted again at once as an r-packet with a new frequency from the thermal emission of the cell. It does
not become a k-packet. With the remaining probability, the packet scatters and keeps its comoving frequency.

With binned opacities and a macro atom, the code uses the binned opacity to search complete bins for an event.
It traces the lines in the selected bin and in each bin that the packet crosses only in part.
The trace stops at the bin edge, the cell boundary or the end of the timestep, whichever comes first.
If the packet crosses the bin edge without an event, the search continues with the same optical depth target.
Only the continuum and the lines that the packet passed contribute to the optical depth of this trace.

The two searches give different probabilities for the same line. In a bin that the packet crosses in part, a line with
the Sobolev optical depth `tau` gives an event with the probability `1 - exp(-tau)`. In a complete bin, the line adds
its weight `w` to the optical depth of the bin, so a single line gives an event with the probability `1 - exp(-w)`.
With the `EXPANSION` weight and `tau = 10`, the probability is almost 1 in a partial bin and 0.63 in a complete bin.
With the `LINEBINNED` weight, `w` is equal to `tau`, so the two probabilities agree.
With the other weights, the results depend on the ratio of the path length in a cell to the width of a bin. If each
path in a cell is shorter than one bin, the code traces all lines. The binned opacities then save no time.

- Options:
    - [RPKT_USE_BINNED_OPACITIES](options.md#rpkt_use_binned_opacities) and
      [VPKT_USE_BINNED_OPACITIES](options.md#vpkt_use_binned_opacities) select the binned opacities for the real and
      for the virtual packets.
    - [BINNED_OPACITY_LINE_WEIGHT](options.md#binned_opacity_line_weight) and
      [LINE_BINNED_CAPPED_TAU_MAX](options.md#line_binned_capped_tau_max) select the weight of a line.
    - [RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY](options.md#rpkt_boundbound_thermalisation_probability) sets the
      thermalisation probability.
- References:
    - the {term}`expansion opacity`: Eastman & Pinto (1993), ApJ, 412, 731-751, doi:10.1086/172957;
    - the line-binned opacity: Fontes, Fryer, Hungerford, Wollaeger & Korobkin (2020), MNRAS, 493, 4143-4171,
      doi:10.1093/mnras/staa485;
    - these modes in ARTIS, with a thermalisation probability of 1: Shingles et al. (2026), submitted to MNRAS,
      arXiv:2611.24627.

## The limits of the method

This section lists the main approximations of the present code. Each item names the options or the
{term}`presets <preset>` that it applies to. [Option presets](presets.md) gives the values of the options in each
preset.

### The motion of the ejecta

The ejecta are in {term}`homologous expansion` for the whole simulation, with every preset. The code solves no
equation of hydrodynamics, so the energy of the decays and of the radiation does not change the velocity of the
matter. The composition of a cell changes only by the decays.

### The lines

- In the default mode, each line has a {term}`Sobolev <Sobolev approximation>` optical depth (see
  [the opacity of the r-packets](#the-opacity-of-the-r-packets)). A line has no width in the comoving frame, so a
  packet meets the line at one point. The binned opacities also take the weight of a line from its Sobolev optical
  depth.
- With [RPKT_USE_BINNED_OPACITIES](options.md#rpkt_use_binned_opacities) or
  [VPKT_USE_BINNED_OPACITIES](options.md#vpkt_use_binned_opacities), the wavelength bins span 60 to 40000 Angstroms.
  A line outside this range adds to no bin, so the binned opacities give it no opacity.

### The terms of order v/c

- With [USE_RELATIVISTIC_DOPPLER_SHIFT](options.md#use_relativistic_doppler_shift) false, the Doppler factor of
  the frequency is the first-order factor $1 - \mathbf{n} \cdot \mathbf{v} / c$. The `classic`, the `nltenebular`,
  and the `nltephotospheric` presets have this value.
- With [USE_COMOVING_DENSITY_AND_PROPER_TIME](options.md#use_comoving_density_and_proper_time) false, which each
  preset of [Option presets](presets.md) has, the densities use the volume in the rest frame, so they are a factor
  $\gamma$ above the comoving densities. All opacities and rates use these densities. The decays, the adiabatic
  cooling, and the Sobolev optical depth use the time $t$ in the rest frame, which is a factor $\gamma$ above the
  proper time of the matter. The Sobolev optical depth of a line is then a factor $\gamma^2$ too large.
- With [RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH](options.md#rpkt_estimators_use_comoving_path_length) false, which
  each preset of [Option presets](presets.md) has, the path-length {term}`estimators <estimator>` of the r-packets add
  $\varepsilon_\mathrm{cmf} \, ds$ for a path $ds$ in the rest frame (see
  [the radiation field model](#the-radiation-field-model)). With the full Doppler factor, the mean intensity is then
  $\gamma (J + \beta H)$ and not $J$. With the first-order Doppler factor, it is $J + \beta H$ to first order in
  $\beta$. $H$ is the radial Eddington flux in the comoving frame, and $\beta = v/c$. The estimator of the gamma-ray
  deposition always has the comoving path length.

### The gas state

- No preset gives a value to
  [NLTE_TIME_DEPENDENT_FIRST_TIMESTEP](options.md#nlte_time_dependent_first_timestep). The ionisation balance and the
  thermal balance of these presets then have no time term (see [the NLTE populations](#the-nlte-populations)).
- The first `num_lte_timesteps` timesteps use {term}`LTE` (see [Plan a simulation](planning.md#the-first-timesteps)).
  The `classic` and the `kilonova_lte` presets have no NLTE levels, so every ion has Boltzmann excitation (see
  [the populations without NLTE levels](#the-populations-without-nlte-levels)).
- Only the NLTE solver has the autoionisation and the dielectronic capture, and only for the levels of
  [autoion.txt](inputfiles.md#autoiontxt). The macro atom, the k-packets, and the thermal balance have neither
  process ([issue 219](https://github.com/artis-mcrt/artis/issues/219)).

### The atomic data

A transition without a collision strength in [transitiondata.txt](inputfiles.md#transitiondatatxt) gets an
approximate collisional rate:

- The thermal collisions of a permitted line use the formula of van Regemorter (1962), ApJ, 136, 906-915,
  doi:10.1086/147445. The mean Gaunt factor `g_bar` in `macroatom.cc` has the value 0.2 for every
  line.
- The thermal collisions of a forbidden line use the effective collision strength
  $\Omega = 0.01 \, g_l \, g_u$ of Axelrod (1980). $g_l$ and $g_u$ are the statistical weights of the two levels.
- The non-thermal excitation of a permitted line also uses the formula of van Regemorter (1962). A forbidden line
  without a collision strength has no non-thermal excitation.

The thermal collisional ionisation uses the formula of Mihalas (1978), eq. 5-79, with the photoionisation cross
section at the threshold. Its Gaunt factor is 0.1 for the ion stage I, 0.2 for the ion stage II, and 0.3 for a
higher ion stage.

### The non-thermal particles

- The `classic` and the `kilonova_lte` presets have no non-thermal ionisation and no non-thermal excitation
  ([NT_SCHEME](options.md#nt_scheme)). All of the deposited lepton energy then heats the gas.
- The deposited energy of the alpha particles and of the fission fragments is heat only (see
  [the decays](#the-decays-and-the-thermalisation-of-the-particles)).
- The `classic`, the `nltenebular`, and the `nltephotospheric` presets deposit the energy of the decay particles at
  once ([PARTICLE_THERMALISATION_SCHEME](options.md#particle_thermalisation_scheme)).
- The `kilonova_lte` preset gives the adiabatic loss rate $E / t$ to every particle
  ([PARTICLE_THERMALISATION_SCHEME](options.md#particle_thermalisation_scheme)). The exact rate of
  `TIMEDEPENDENT_WITH_ADIABATIC_LOSS` is $E (E + 2 m c^2) / ((E + m c^2) \, t)$, which is $2 E / t$ for a
  non-relativistic particle ([issue 693](https://github.com/artis-mcrt/artis/issues/693)).

### The Monte Carlo noise

The estimators of each cell have Monte Carlo noise, and no check of the code measures it. [Analyse the
results](analysis.md#is-the-packet-count-sufficient) gives a test with a second run.
