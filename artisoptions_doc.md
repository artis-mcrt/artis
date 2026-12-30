```c++
// --- Packets and timesteps ---

// The number of energy packets of all MPI ranks together. Each rank gets an equal share, and the first ranks also
// get one packet each of the remainder. The OpenMP threads of a rank share the packets of that rank.
constexpr std::int64_t NUM_PACKETS;

// Seed the cells at tmin with k-packets that carry the decay energy from t_model to tmin and the snapshot
// energy at t_model (the q column of model.txt [erg/g]). The q value already includes the adiabatic losses
// before t_model. The expansion from the decay time to tmin, and from t_model to tmin for q, reduces each energy.
constexpr bool INITIAL_PACKETS_ON;

// True: every pellet gets the same energy, and the decay time of each pellet is a sample of the decay curve.
// False: the decay times are uniform between the first decay time and tmax, and the energy of each pellet
// follows the decay power at its time.
constexpr bool UNIFORM_PELLET_ENERGIES;

// True: two input files give the energy source, and the radioactive decays give no energy. energydistribution.txt
// gives the energy of each model cell [erg]. energyrate.txt gives the cumulative fraction F(t) of that energy that
// the model cells release by the time t. F is linear in t between the rows.
//
// The energy of a model cell goes to its propagation cells by volume. Each pellet samples its propagation cell from
// these energies and its release time from F, between tmin and tmax. At the release time, the pellet becomes a
// k-packet in its propagation cell. With INITIAL_PACKETS_ON, the pellets also carry the energy that the model cells
// release before tmin. This energy seeds the cells at tmin and keeps tdecay / tmin of its energy, as for a decay. The
// q column of model.txt has no effect.
//
// The initial temperature of a cell comes from the input energy that the cell releases before the midpoint t_mid of
// the first timestep. A release at the time t keeps t / t_mid of its energy. The thermal balance adds the analytic
// release rate of the timestep as heating. The nuclides of model.txt still decay and change the composition, but all
// analytic decay powers in deposition.out and in the estimators files are zero. The option requires
// UNIFORM_PELLET_ENERGIES = true.
constexpr bool THERMAL_ENERGY_INPUT_FROM_FILES;

// The timestep scheme:
// - LOGARITHMIC;
// - CONSTANT;
// - LOGARITHMIC_THEN_CONSTANT, a hybrid scheme;
// - CONSTANT_THEN_LOGARITHMIC, a hybrid scheme.
// The hybrid schemes need TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS and TIMESTEP_SIZE_TRANSITION_TIME_DAYS. The number of
// constant timesteps must be below the total number of timesteps, or the run stops.
constexpr TimeStepSizeMethod TIMESTEP_SIZE_METHOD;

// The maximum width of a constant timestep in days. The code divides the constant interval into equal timesteps of
// at most this width. The hybrid schemes need a positive value. With the other schemes, a value gives a compile
// error.
constexpr std::optional<double> TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS;

// The time of the change between the two schemes in days. The hybrid schemes need a value between tmin and tmax
// of input.txt. With the other schemes, a value gives a compile error.
constexpr std::optional<double> TIMESTEP_SIZE_TRANSITION_TIME_DAYS;

// --- Grid and composition ---

// Set GridType::CARTESIAN3D to map a 1D, a 2D, or a 3D spherical model onto a 3D Cartesian grid. No value keeps the
// grid type of model.txt. Each other grid type (GridType::SPHERICAL1D, GridType::CYLINDRICAL2D,
// GridType::SPHERICAL2D, and GridType::SPHERICAL3D) is valid only when it equals the grid type of model.txt. Any
// other combination stops the run.
constexpr std::optional<GridType> GRID_TYPE_OVERRIDE;

// The size of the 3D Cartesian grid for a 1D, a 2D, or a 3D spherical model. A 3D Cartesian model.txt sets the
// size, and the code ignores these values. The three values must be equal and positive, because the code assumes
// cubic cells.
constexpr int CUBOID_NCOORDGRID_X;
constexpr int CUBOID_NCOORDGRID_Y;
constexpr int CUBOID_NCOORDGRID_Z;

// On a 2D cylindrical or a 3D Cartesian grid, empty every propagation cell with a centre outside the sphere of
// radius vmax * tmin. A packet that enters a cell with an inner corner outside the sphere escapes at once. A
// spherical grid of each type ends at that sphere, thus the option has no effect on it. sn3d stops if a propagation
// cell that keeps its matter has a corner that moves at the speed of light or faster.
constexpr bool FORCE_SPHERICAL_ESCAPE_SURFACE;

// Convert a mass fraction to a number density with the mean atomic mass of the nuclear composition of the cell,
// including the stable component, instead of the mass in compositiondata.txt.
constexpr bool USE_CALCULATED_MEANATOMICWEIGHT;

// Include the clumping of the gas in a cell in the rates of the collisions, the recombination, the charge transfer, and
// the free-free processes. The code multiplies these rates by the clumping factor of the cell:
// - collisional excitation, de-excitation, ionisation, and recombination;
// - radiative and stimulated recombination, and dielectronic capture;
// - free-free heating and cooling, and bound-free cooling;
// - the charge transfer reactions;
// - the photoionisation equilibrium of the elements without NLTE levels. The Saha balance is unaffected.
// With USE_LUT_PHOTOION, the stimulated recombination correction inside the tabulated photoionisation
// coefficients cannot include the clumping factor of the cell. The stimulated recombination then gets the factor
// only through the departure ratios of the packet opacity.
constexpr bool USE_MICROCLUMPING;

// The clumping factor of a cell from the time and the radial velocity. The code passes
// globals::timesteps[nts].mid and grid::get_modelcell_mean_radial_pos_tmin(mgi) / globals::tmin [cm/s]. The
// result must be finite and at least 1. A value of 1 means no clumping. This function has an effect only with
// USE_MICROCLUMPING.
constexpr float MICROCLUMPING_FACTOR(double tmid, double rad_vel);

// --- Atomic data and limits ---

// Keep only one level, and no transition, for the highest ion stage of each element.
constexpr bool SINGLE_LEVEL_TOP_ION;

// Take the photoionisation cross section from the table point at or below the frequency, as classic ARTIS did,
// instead of a linear interpolation.
constexpr bool PHIXS_CLASSIC_NO_INTERPOLATION;

// The number of temperature points of the rate coefficient tables, spaced in log T between MINTEMP and MAXTEMP.
constexpr int RATECOEFF_TABLESIZE;

// Select the quadrature of the rate coefficient integrals over the frequency range of a photoionisation
// cross-section table. The option applies to the integrals of these coefficients:
// - the spontaneous recombination coefficient;
// - the bound-free cooling coefficient;
// - the photoionisation coefficient;
// - the bound-free heating coefficient.
// The values of the option select these quadratures:
// - false: one 61-point Gauss-Kronrod quadrature over the whole frequency range. It does not resolve the structure of
//   a cross section with more table points than that, so a coefficient can be wrong by some percent.
// - true: the composite Simpson rule with a sample at each table point and at the middle of each table interval. It
//   resolves the cross section, but it needs more evaluations of the integrand. It is accurate only if a table
//   interval is not wider than approximately k T / h, so the error increases at a low temperature.
//
// The frequency range of each integral starts at the threshold frequency nu_edge and ends at the last table point.
// For a phixsdata.txt file without phixsdata_v2.txt, it ends at 10 times nu_edge.
//
// Do not use the value true with PHIXS_CLASSIC_NO_INTERPOLATION. The cross section then has a step at each table
// point, and the error of the Simpson rule can be tens of percent.
//
// A GPU build uses the Simpson rule for both values. For false, it has 2 * NPHIXSPOINTS + 1 equally spaced samples,
// and most of them do not lie on a table point.
constexpr bool RATECOEFF_INTEGRALS_USE_SIMPSON_RULE;

// The limits [K] of T_e, T_J, the initial temperature, and the T_R of the whole spectrum. The code clamps them
// into this range. The rate coefficient tables cover this range, and the accelerator rejects a step outside it.
// The bins of the radiation field have their own T_R limits in radfield.cc.
constexpr double MINTEMP;
constexpr double MAXTEMP;

// The temperature [K] at which the code calibrates the total recombination rate of each ion to
// recombrates.txt, if that file exists.
constexpr double RECOMBCALIBRATION_T_ELEC;

// The lower bound of the level populations and the ion populations [cm^-3]. A level population from the NLTE solver
// has no lower bound, and an absent element has zero population. The lower bound of the electron density nne is the
// larger value of MINPOP and the smallest normal 32-bit float, which is approximately 1.18e-38 (MINNNE in ltepop.h).
constexpr double MINPOP;

// --- Ionisation and excitation ---

// The number of excited levels of the ion in full NLTE. The ground state and the superlevel do not count.
constexpr int ION_NLEVELS_EXCITED_NLTE(int element_z, int ionstage);

// Add a collisional transition with no radiative rate between each of the lowest n levels and every other level
// of the ion where the data has none. A level without a transition has no NLTE solution. Return zero for no
// added transitions.
constexpr int NLEVELS_ADD_MISSING_COLLISIONAL_TRANSITIONS(int element_z, int ionstage);

// Use the radiation temperature T_J instead of T_e in the Boltzmann factor of the excitation, also for the
// sublevels of a superlevel. With false, the T_e finder also calculates the ionisation rates of the ground
// continua of the elements without NLTE levels again at each trial T_e. An element with FORCE_SAHA_ION_BALANCE
// gets no such rate, because the Saha balance does not use it.
// COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS needs the value false.
constexpr bool LTEPOP_EXCITATION_USE_TJ;

// Force the Saha ionisation balance of an element. The NLTE solver replaces the ground level row of each ion
// above the lowest solved ion with the Saha constraint, and the elements without NLTE levels use the Saha phi
// function. The rate equations of the element then hold only the transitions inside each ion, so they have no
// ionisation, recombination, or charge transfer. The element also gets no time-dependent ionisation term, and always
// the LU solver. Each NLTE level of the element then needs a bound-bound transition (see
// NLEVELS_ADD_MISSING_COLLISIONAL_TRANSITIONS). A level without one makes the matrix singular.
constexpr bool FORCE_SAHA_ION_BALANCE(int element_z);

// The largest iteration number of the NLTE/Te/Spencer-Fano loop of a cell. The first pass is iteration 0, so a
// cell makes at most NLTE_TE_NNE_MAXITER + 1 passes. With NT_SPENCERFANO and COLLISIONAL_HEATING_FROM_LEVELPOPS, a
// cell makes one more pass when an element falls back to LTE or leaves the LTE fallback in the last pass. That pass
// makes the excitation list of the Spencer-Fano solution again, because the list holds no transition of an element in
// the LTE fallback. The number of extra passes cannot exceed the number of elements.
constexpr int NLTE_TE_NNE_MAXITER;

// Anderson acceleration (Anderson 1965, Journal of the ACM, 12, 547-560, doi:10.1145/321296.321305) of the
// NLTE/Te/Spencer-Fano iteration. The iteration maps the state of one pass to the state of the next pass. The state
// holds the logarithms of the electron temperature, of the electron density, and of the population of each significant
// ion (see NLTE_SIGNIFICANT_ION_FRACTION in nltepop.h). The charge transfer reactions move population between two
// elements and hold nne, so the ion populations make that mode visible to the accelerator. update_grid.cc sets the
// maximum number of ions in the state and the maximum depth.
//
// With the acceleration on, the accelerator combines the last iterates so that the residual of the combination
// is minimal. The next pass then starts from that combination. False keeps the plain successive substitution.
//
// The accelerator forgets its history when an element falls back to LTE or changes its solved ion range, because
// the map is then discontinuous. It also forgets its history when the set of significant ions changes, because
// the state is then different. A new non-thermal solution also clears the history. The loop rejects five kinds
// of step:
// - a step outside [MINTEMP, MAXTEMP];
// - a step with an electron density below its lower bound (see MINPOP);
// - a step with an electron density above the total electron density of the cell;
// - a step with an ion population below MINPOP or above the population of its element;
// - a step away from the map output that is larger than twice the residual.
// The convergence test comes before the injection, so a converged cell keeps the output of a plain pass. A cell
// that reaches NLTE_TE_NNE_MAXITER also ends with a plain pass. A pass with a new non-thermal solution (see
// SF_RE_SOLVE_WITHIN_TIMESTEP_MIN_NNEPERION_FRACDIFF) makes no injection. If nne per ion differs by more than
// NLTE_TE_NNE_RELTOL from that of the previous non-thermal solution of the timestep, the loop does not stop before
// the NLTE solutions of that pass. These NLTE solutions are the first with the new non-thermal solution. If the
// test before them passed, the loop tests the convergence again after them, as it does without the acceleration.
constexpr bool NLTE_TE_NNE_USE_ANDERSON_ACCEL;

// The relative tolerance of the NLTE/Te/Spencer-Fano iteration for T_e and nne. Without the acceleration, the
// loop stops when the change of each value between two passes is at or below the tolerance. With the
// acceleration, the loop also needs an estimate of the remaining error at or below the tolerance.
//
// The estimate is change * rho / (1 - rho), where rho is the ratio of the last two changes of that value,
// limited to [0.5, 0.95]. The first sample after a reset uses rho = 0.5. T_e and nne each get an estimate, and
// the larger one counts. A pass with a changed map skips the estimate. With the charge transfer reactions or
// the acceleration, the same value is the tolerance of the ion population test. With the acceleration, it is also
// the limit for the difference of nne per ion between two non-thermal solutions (see
// NLTE_TE_NNE_USE_ANDERSON_ACCEL).
constexpr double NLTE_TE_NNE_RELTOL;

// Solve the NLTE rate matrix with the Grassmann-Taksar-Heyman (GTH) state elimination (Grassmann, Taksar & Heyman 1985,
// Operations Research, 33, 1107-1116, doi:10.1287/opre.33.5.1107) instead of the LU decomposition with a normalisation
// row. The rate matrix is the transpose of a Markov chain generator. GTH never reads the diagonal and makes no
// subtraction, so each population gets a relative accuracy, also when the populations span many orders of magnitude.
// GTH needs no equilibration, no balance vector, and no iterative refinement. An element with FORCE_SAHA_ION_BALANCE or
// a time-dependent timestep (see NLTE_TIME_DEPENDENT_FIRST_TIMESTEP) uses the LU solver, because the Saha rows and the
// time term break the generator structure. The steady-state timesteps still use GTH.
constexpr bool NLTE_USE_GTH_SOLVER;

// Solve the ionisation balance and the thermal balance with a time term from this timestep on, as the SUMO code
// does (Pognan, Jerkstrand & Grumer 2022, MNRAS, 510, 3806-3837, doi:10.1093/mnras/stab3674, eqs. 8 and 17).
// No value keeps the statistical equilibrium and the steady-state thermal balance for the whole run. With a
// value, the ion populations of each NLTE element and the electron temperature of each cell with a thermal
// balance get a backward Euler term from the previous grid update. The excitation inside each ion stays in
// statistical equilibrium. A value must be zero or positive.
//
// The solver stores the ion populations as fractions of the element population and rebuilds the previous nne
// from these fractions and the current element densities. The expansion and the radioactive decay then add no
// terms, and a decay daughter atom takes the current ionisation distribution of its element. A cell without a
// previous solution uses the steady-state equations for one timestep. This applies to the first NLTE timestep
// of the cell and to the timestep after an LTE or thick timestep. It also applies if one element of the cell fell
// back to LTE. All elements and the thermal balance of the cell then have no time term in the next timestep.
//
// A time-dependent timestep always uses the LU solver, because the time term breaks the generator structure
// that NLTE_USE_GTH_SOLVER needs. Elements with FORCE_SAHA_ION_BALANCE and elements without NLTE levels keep
// their equilibrium ionisation balance. The error of the backward Euler step is first order in width/mid. Keep
// width/mid at 0.1 or less.
//
// The k-packets carry the same energy budget. Each time a k-packet selects a cooling process, its energy gets
// the factor 1 - (c_adiabatic + c_heatcapacity) / heating of its cell, limited to [0, 100] (see kpkt.cc). A
// cell without heating uses the factor 1. The factor applies in every timestep with a thermal balance, also
// without this option. With this option, the stored thermal energy also stays out of the radiation field. A
// gas that cools releases its stored energy into the packets, and the factor is then above 1. The code removes
// no k-packet.
//
// The "cooling:" line of the estimators file does not contain c_heatcapacity, because that file keeps its
// format. The heating and the cooling of that file therefore do not balance with this option. The rank log
// gives c_heatcapacity and the k-packet energy factor of each cell.
constexpr std::optional<int> NLTE_TIME_DEPENDENT_FIRST_TIMESTEP;

// Reject an NLTE solution that is not physical. Each of these faults rejects the solution:
// - a population that is not finite;
// - a ground population below MINPOP;
// - a population below -MINPOP;
// - a population inversion above STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL in an ion that holds more than
//   1e-4 of the element. An ion with a smaller share gives only a warning.
// Without this option, the solver replaces a negative population with the Boltzmann population. That
// population can be much larger, and a partition function can then overflow.
constexpr bool STRICT_POPULATION_CHECKING;

// The population of a level per statistical weight, relative to the same ratio of the ground level, above
// which STRICT_POPULATION_CHECKING rejects the solution. This value has an effect only with
// STRICT_POPULATION_CHECKING.
constexpr float STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL;

// The same ratio above which the solver logs a warning. This value has an effect only with
// STRICT_POPULATION_CHECKING. It must be 1 or more, and below STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL.
constexpr float STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING;

// After a failed NLTE solution of an element, remove the highest ion, or the lowest ion when the highest ion
// cannot go, and solve again. An ion can go only when its ground population, each NLTE excited population, and its
// superlevel population are each below this fraction of the element population. With no value, or when no ion can go,
// the whole element falls back to LTE. A value must be below 1e-4 (NLTE_SIGNIFICANT_ION_FRACTION in nltepop.h).
constexpr std::optional<double> NLTE_LIMIT_ION_STAGES_MAX_LEVELPOP_OVER_ELEMENTPOP_REMOVE_ION;

// Include the charge transfer reactions in the NLTE population solver. The published fits come from
// data/chargetransfer.txt, which names the source of each reaction:
// - the reactions with hydrogen from the Cloudy data files: Kingdon & Ferland (1996), ApJS, 106, 205-211,
//   doi:10.1086/192335, with the later updates of Cloudy;
// - the reactions of Ge, Se, Br, Kr, Rb, and Xe with hydrogen: Sterling & Stancil (2011), A&A, 535, A117,
//   doi:10.1051/0004-6361/201117584;
// - the recombination with neutral helium: Arnaud & Rothenflug (1985), A&AS, 60, 425-457, bibcode
//   1985A&AS...60..425A.
//
// The code estimates the other electron
// captures from a neutral donor at startup (see chargetransfer.cc). A singly charged ion gets a flat rate of
// 1e-12 cm3/s, the median of the tabulated rates, for an energy release up to 4 eV. Above 4 eV it gets the
// radiative floor of 1e-14 cm3/s. An ion with a charge of two or more gets a multichannel Landau-Zener
// estimate (Butler & Dalgarno 1980, ApJ, 241, 838-843, doi:10.1086/158395), with the levels of the lower ion as the
// capture channels.
//
// The reverse rates come from detailed balance. The rates enter the NLTE rate matrix as per-ion coefficients
// between neighbouring ion stages. A reaction is active only when both elements have NLTE levels and a free
// ionisation balance. Both sides of the reaction then get their transition, and the total ionic charge stays
// constant. The solver adds no reaction heat to the thermal balance.
constexpr bool ENABLE_CHARGE_TRANSFER_REACTIONS;

// --- Heating and cooling ---

// Sum the collisional heating from the level populations instead of the Monte Carlo estimator. The sum holds the
// collisional de-excitation and the collisional (three-body) recombination, as the estimator does.
// The level populations of an element without NLTE levels do not follow a non-thermal excitation, so the sum would
// lose the heat of its collisional de-excitation. The same applies in a cell where the last NLTE solve of an
// element fell back to LTE. With this option, the non-thermal excitation energy of such an element therefore goes
// to the heating, and its packets become k-packets.
//
// Level populations that are Boltzmann at T_e make the de-excitation part of the sum equal to the collisional
// excitation cooling. The lines of an ion with such populations therefore have no net cooling.
// COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS selects a different term for these ions.
constexpr bool COLLISIONAL_HEATING_FROM_LEVELPOPS;

// Give each line of an ion with Boltzmann level populations at T_e the heat of a two-level macro atom. The option
// needs COLLISIONAL_HEATING_FROM_LEVELPOPS true, LTEPOP_EXCITATION_USE_TJ false, and no value of
// RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY. With a value of RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY, the
// packets use no macro atom for the lines.
//
// Two groups of ions have such populations. The first group is the ions without NLTE levels. The second group is
// the ions of an element whose last NLTE solve in the cell fell back to LTE. For each line of these ions, the term
// of the collisional heating is the energy flow of a two-level macro atom:
// [n_l C_lu + (n_l B_lu - n_u B_ul) beta J_nu] dE C_ul / (beta A_ul + C_ul).
// With false, the term is n_u C_ul dE, so the lines of these ions have no net cooling.
//
// The first factor is the rate of the excitations of the upper level by collisions and by the net absorption of
// radiation. C_ul / (beta A_ul + C_ul) is the probability of a collisional de-excitation. The populations are the
// Boltzmann populations, as for the line opacity, so the formula is different from the statistical equilibrium of
// the two levels. It uses only the rates of the line, so it ignores the cascades through the other levels of the ion.
// It also has no term for a macro atom that an ionisation or a recombination activates. With a Planck field at T_e,
// the net cooling of a line is zero.
//
// The symbols of the formula are:
// - n_l and n_u: the populations of the lower and the upper level;
// - C_lu and C_ul: the collisional rates of the line for each atom;
// - A_ul, B_lu, and B_ul: the Einstein coefficients of the line;
// - dE: the energy of the line;
// - beta: the Sobolev escape probability (1 - exp(-tau)) / tau of Kromer & Sim (2009), MNRAS, 398, 1809-1826,
//   doi:10.1111/j.1365-2966.2009.15256.x, with the optical depth tau of the line at the middle of the timestep;
// - J_nu: the mean intensity of the radiation field model of the cell.
constexpr bool COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS;

// The bound-free cooling coefficient of each (level, target) continuum is per population of the target level of
// the upper ion, like the spontaneous recombination coefficient alpha_sp. True multiplies it by the population
// of that target level. False (classic ARTIS) multiplies it by the population of the whole upper ion. A level
// with several targets then shares the ion population among them by their LTE fractions, and a level with one
// target gets the whole ion population.
constexpr bool BFCOOLING_USELEVELPOPNOTIONPOP;

// Store a bound-free heating estimator for each ground continuum. Multiply the analytic bound-free heating of
// each level by the ratio of the estimator to the analytic rate of the nearest ground continuum. The estimator holds the
// heating by the packets, so it corrects the error of the radiation field model for the ground levels. An excited level
// gets the ratio of a continuum with a different threshold. That ratio can be too large by many orders of magnitude if
// the fit has a wrong slope. For example, a fit without bins can give T_R = MINTEMP in the first NLTE timestep, and T_e
// then becomes MAXTEMP. Without USE_LUT_PHOTOION, set MULTIBIN_RADFIELD_FIRST_TIMESTEP to the first NLTE timestep to
// prevent this. With USE_LUT_PHOTOION, the analytic rate of the ratio uses the radiation field fit that the cell held
// before the grid update. Without it, the ratio uses the new fit.
constexpr bool USE_ION_BFHEATING_ESTIMATORS;

// Select the stimulated recombination factor of the analytic bound-free heating.
// - false: the LTE factor 1 - exp(-h nu / (k T_R)). The heating coefficients depend only on the radiation field,
//   so the grid update calculates them once for each cell.
// - true: the factor 1 - b exp(-h (nu - nu_edge) / (k T_e)) of the photoionisation rate, where b is the modified
//   departure ratio n_upper nne Phi(T_e) / n_lower of the continuum and Phi is the Saha factor without its
//   exponential. The heating rate and the photoionisation rate of a continuum then agree in an NLTE cell. With
//   BFCOOLING_USELEVELPOPNOTIONPOP, the net heating also equals the recombination cooling in LTE at T_e (Mihalas
//   1978, Stellar Atmospheres, 2nd ed., W. H. Freeman, San Francisco). The factor depends on T_e and on the
//   populations, so the T_e solver calculates the heating coefficients at each trial T_e, and the grid update is
//   slower. This value needs USE_LUT_PHOTOION false, because the photoionisation tables use the LTE factor at T_R.
//   A static_assert checks this.
constexpr bool BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR;

// Write the heating and the cooling rate of each ion to the estimators file, in addition to the totals. A
// bound-free term belongs to the lower ion of the continuum, and a collisional term belongs to the ion that
// holds the level. The free-free heating estimator holds no per-ion information, so each ion gets the share
// that it has in the free-free opacity. The per-ion collisional heating needs COLLISIONAL_HEATING_FROM_LEVELPOPS. A
// cell without a thermal balance gets no per-ion values.
constexpr bool WRITE_ION_HEATING_COOLING_RATES;

// --- Radiation field and estimators ---

// Take the photoionisation rate coefficient from a table for a Planck radiation field, instead of an integral
// over the radiation field of the cell. The table value gets the dilution factor W of the cell and the ratio of
// the Monte Carlo estimator to the blackbody rate of the nearest ground continuum.
constexpr bool USE_LUT_PHOTOION;

// Fit a dilute blackbody to each frequency bin of the radiation field, in addition to the fit of the whole spectrum
// (Shingles et al. 2020, MNRAS, 492, 2029-2043, section 2.2, doi:10.1093/mnras/stz3412). The value is the first
// timestep at which radfield() reads the fits of the bins, and it must be at or after the first NLTE timestep. The fit
// of the whole spectrum stays the fallback for a bin without a fit. No value turns off the fits of the bins. A value
// needs USE_LUT_PHOTOION false, because the tables assume a Planck function. A static_assert checks this.
constexpr std::optional<int> MULTIBIN_RADFIELD_FIRST_TIMESTEP;

// The number of bins, including the T_e superbin. This value has an effect only with a value of
// MULTIBIN_RADFIELD_FIRST_TIMESTEP.
constexpr int RADFIELDBINCOUNT;

// The frequency range of the regular bins [Hz], e.g. CLIGHT / (lambda[Angstrom] * 1e-8). These values have an
// effect only with a value of MULTIBIN_RADFIELD_FIRST_TIMESTEP.
constexpr double RADFIELDBINS_NU_MIN;
constexpr double RADFIELDBINS_NU_MAX;

// The upper frequency of the T_e superbin, the last bin above RADFIELDBINS_NU_MAX. The temperature of this bin
// is the electron temperature of the cell. Only its dilution factor comes from the fit. The slope of the spectrum in
// this bin can thus be wrong, and the bound-free heating by the photons of the bin can be wrong by a factor of 100 or
// more. This value has an effect only with a value of MULTIBIN_RADFIELD_FIRST_TIMESTEP.
constexpr double RADFIELDBINS_T_E_SUPERBIN_NU_MAX;

// Store the Jb_lu estimators of the lines that radfield::init() selects. This needs RPKT_USE_BINNED_OPACITIES
// false.
constexpr bool DETAILED_LINE_ESTIMATORS_ON;

// Store the detailed bound-free rate estimators, and use them from this timestep on, inclusive. No value turns off the
// detailed estimators. A value needs USE_LUT_PHOTOION false.
constexpr std::optional<int> DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP;

// Select the continua that the detailed bound-free estimators track. This function has an effect only with a
// value of DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.
constexpr bool DETAILED_BF_ESTIMATORS_LEVEL_SELECTED(int element_z, int ionstage, int level);

// --- Non-thermal particles ---

// How the code deposits the energy of the non-thermal leptons.
// NT_OFF: no non-thermal ionisation.
// NT_SPENCERFANO: the Spencer-Fano solution (Kozma & Fransson 1992, ApJ, 390, 602-621, doi:10.1086/171311;
// Shingles et al. 2020, MNRAS, 492, 2029-2043, section 2.5, doi:10.1093/mnras/stz3412). It also gives the non-thermal
// excitation rates for the NLTE population solver, the macroatom, and the NTLEPTON packets.
// NT_AXELRODAPPROX: the work function approximation of Axelrod (1980, PhD thesis, University of California,
// Santa Cruz). The ion balance gets the ionisation rates of that approximation, with no excitation rates. The
// lepton packets deposit all of their energy as heat, and the thermal balance counts all of it as heat.
// With NT_SPENCERFANO, the first Spencer-Fano solution of a cell comes one timestep after its first NLTE solution.
// The line num_lte_timesteps of input.txt gives the number of LTE timesteps, and the timestep numbers start at 0:
// - a timestep before num_lte_timesteps has LTE populations, and the ion balance has no non-thermal ionisation;
// - the timestep num_lte_timesteps has NLTE populations with the ionisation rates of the work function approximation;
// - the timestep num_lte_timesteps + 1 and each later timestep have the Spencer-Fano solution, except in a thick cell.
// For example, with num_lte_timesteps = 2, timestep 2 has the approximation and timestep 3 has the first solution.
// Until the first Spencer-Fano solution, a cell has no non-thermal excitation and only single ionisations. Its
// lepton packets give 97 percent of their energy to heat and 3 percent to ionisation. A cell with no lepton
// deposition also has these values, and so does a cell after an LTE or thick timestep until its next solution.
constexpr NonThermalScheme NT_SCHEME;

// The energy grid of the Spencer-Fano solution is not an option of artisoptions.h. SFPTS (the number of energy
// points) is in nonthermal.h, and SF_EMIN and SF_EMAX (the grid limits in eV) are at the top of nonthermal.cc.
// They apply to every preset.

// The fractional change of nne per ion that gives a new Spencer-Fano solution in a later NLTE iteration of the same
// timestep. The value 0.5 means 50 percent, and nne per ion is nne divided by the total ion density.
//
// From timestep num_lte_timesteps + 1, the code solves the Spencer-Fano equation at the first NLTE iteration of each
// timestep. A later iteration of the same timestep keeps that solution, unless nne per ion changed by this fraction or
// more. A value of 0 gives a new solution at each iteration. With COLLISIONAL_HEATING_FROM_LEVELPOPS, an iteration
// also makes a new solution after an element falls back to LTE or leaves the LTE fallback.
// This value has an effect only with NT_SPENCERFANO.
constexpr double SF_RE_SOLVE_WITHIN_TIMESTEP_MIN_NNEPERION_FRACDIFF;

// Include non-thermal excitation only from the lowest NTEXCITATION_MAXNLEVELS_LOWER levels of an ion and to
// its lowest NTEXCITATION_MAXNLEVELS_UPPER levels, because these transitions slow the solver. A zero in either
// value includes no transition. These values have an effect only with NT_SPENCERFANO.
constexpr int NTEXCITATION_MAXNLEVELS_LOWER;
constexpr int NTEXCITATION_MAXNLEVELS_UPPER;

// The number of stored non-thermal excitation rates. The solver keeps the transitions with the largest
// deposition fractions. A transition outside the list gets no excitation rate. Its part of the deposition
// energy becomes k-packets, and the T_e solver counts that part as heating. The list never holds a transition of
// Fe V, because its small atomic data set lets the excitation empty the ground multiplet. It also holds no transition
// of an ion with a very small population. This value has an effect only with NT_SPENCERFANO.
constexpr int MAX_NT_EXCITATIONS_STORED;

// Divide by the valence shell potential of the ion, instead of the potential of each shell, in the effective
// ionisation potential and the ionisation rates. Not compatible with NT_MAX_AUGER_ELECTRONS above zero. This option
// has an effect only with NT_SPENCERFANO.
constexpr bool NT_USE_VALENCE_IONPOTENTIAL;

// The maximum number of Auger electrons that one impact ionisation releases, from the shell probabilities.
// Zero gives one electron per ionisation. This value has an effect only with NT_SPENCERFANO.
constexpr int NT_MAX_AUGER_ELECTRONS;

// Add the source term of the Auger electrons to the Spencer-Fano equation. This option has an effect only with
// NT_SPENCERFANO.
constexpr bool SF_AUGER_CONTRIBUTION_ON;

// The thermalisation of the non-thermal particles (positrons, electrons, and alpha particles):
// - INSTANTFULLDEPOSITION deposits the particle energy at once;
// - TIMEDEPENDENT keeps the particles in the gas of their cell, and they lose their energy over time at the
//   collisional loss rate for the density of the cell;
// - TIMEDEPENDENT_WITH_ADIABATIC_LOSS adds the adiabatic loss rate E (E + 2 m c^2) / ((E + m c^2) t) of the
//   kinetic energy E to the collisional loss rate. This rate is 2E/t for a non-relativistic particle. Only the
//   collisional share of the lost energy heats the gas;
// - TIMEDEPENDENT_WITH_ADIABATIC_LOSS_ULTRARELATIVISTICLIMIT is the same as TIMEDEPENDENT_WITH_ADIABATIC_LOSS, but it
//   uses the ultra-relativistic limit E/t of the adiabatic loss rate. This rate is a factor of 2 too low for a
//   non-relativistic particle, for example an alpha particle from a radioactive decay;
// - TIMEDEPENDENTWITHGAMMAPRODUCTS is the same as TIMEDEPENDENT, and it also gives this gradual energy loss to the
//   electrons and positrons from Compton scattering, photoelectric absorption, and pair production, instead of an
//   instant deposition;
// - BARNES and WOLLAEGER use analytic thermalisation efficiencies (Barnes, Kasen, Wu & Martínez-Pinedo 2016,
//   ApJ, 829, 110, doi:10.3847/0004-637X/829/2/110; Wollaeger, Korobkin, Fontes, Rosswog, Even, Fryer, Sollerman,
//   Hungerford, van Rossum & Wollaber 2018, MNRAS, 478, 3298-3334, doi:10.1093/mnras/sty1018).
constexpr ParticleThermalisationScheme PARTICLE_THERMALISATION_SCHEME;

// --- Gamma rays ---

// The thermalisation of the gamma-ray photons. FREQUENCYDEPENDENT transports the gamma rays with the Monte
// Carlo method, with frequency-dependent opacities unless GAMMA_USE_KAPPA_GREY has a value. BARNES, WOLLAEGER,
// and GUTTMAN deposit a fraction of the gamma energy at once, from an analytic thermalisation efficiency. See
// PARTICLE_THERMALISATION_SCHEME for the first two references. GUTTMAN: Guttman, Shenhar, Sarkar & Waxman 2024,
// MNRAS, 533, 994-1011, doi:10.1093/mnras/stae1795.
//
// The deposited fraction is 1 - exp(-tau). BARNES takes tau = (t_ineff / t)^2, with t_ineff from the ejecta mass and
// the mean ejecta velocity. WOLLAEGER takes the radial optical depth to the edge of the grid of a grey opacity of
// 0.1 cm^2/g. GUTTMAN takes the mean over 100 random directions of 1 - exp(-tau) with a grey opacity of
// 0.03 cm^2/g. The directions are isotropic in the rest frame, or in the comoving frame with
// USE_COMOVING_DENSITY_AND_PROPER_TIME. These opacities are constants in gammapkt.cc, and no option changes them.
constexpr GammaThermalisationScheme GAMMA_THERMALISATION_SCHEME;

// Use the XCOM table for the gamma-ray photoelectric absorption instead of the Si and Fe power laws of
// Ambwani & Sutherland 1988, ApJ, 325, 820-827, doi:10.1086/166052, eq. 2, after Veigele 1973, Atomic Data and
// Nuclear Data Tables, 5, 51-111, doi:10.1016/S0092-640X(73)80015-4. This option needs the FREQUENCYDEPENDENT
// GAMMA_THERMALISATION_SCHEME and no value of GAMMA_USE_KAPPA_GREY.
constexpr bool GAMMA_USE_XCOM_PHOTOION;

// Replace the frequency-dependent gamma-ray opacity with this grey opacity [cm^2/g]. No value keeps the
// frequency-dependent opacity. A value needs the FREQUENCYDEPENDENT GAMMA_THERMALISATION_SCHEME.
constexpr std::optional<double> GAMMA_USE_KAPPA_GREY;

// Keep the escaped gamma-ray packets in the packet files, and write gamma_light_curve.out and gamma_spec.out.
constexpr bool KEEP_ESCAPED_GAMMAS;

// --- Real packets ---

// The frequency limits of the UVOIR spectra and of the blackbody sampling of a k-packet [Hz]
constexpr double NU_MIN_R;
constexpr double NU_MAX_R;

// Sample the electron scattering direction of a real packet from the dipole phase function of Thomson scattering,
// 1 + cos^2(theta) for unpolarised light. The sampling uses the rejection method of Code & Whitney (1995), ApJ,
// 441, 400-407, doi:10.1086/175363. False gives isotropic scattering.
//
// The option does not change a line scattering or a k-packet emission. Both functions give a mean cos(theta) of zero,
// so the transport and the spectra and light curves averaged over all directions agree within the Monte Carlo noise.
// The option changes the polarisation, and the spectra for each viewing angle of an aspherical model with much electron
// scattering. A virtual packet and the new Stokes parameters of POL_ON use the dipole function, so VPKT_ON and POL_ON
// need this option.
constexpr bool DIPOLE;

// Track the Stokes parameters and write specpol.out, emissionpol.out, and absorptionpol.out. This needs DIPOLE.
constexpr bool POL_ON;

// Use the full relativistic Doppler factor instead of the first-order 1 - n.v/c. The line resonance distance
// and the walk over the binned opacities then use a linear interpolation of the frequency along the path. The
// aberration of a direction and the solid-angle factor of a virtual packet are exact for both values.
constexpr bool USE_RELATIVISTIC_DOPPLER_SHIFT;

// Select the frame of the density and of the time in the calculation of the gas state, the opacities, and the decays:
// - false: the densities are the mass and the particle numbers per volume in the rest frame, and the time is the time t
//   since the explosion in the rest frame.
// - true: the densities are the comoving densities, which are a factor gamma lower, and the time of the matter is the
//   proper time t / gamma. gamma is 1 / sqrt(1 - <v^2> / c^2), and <v^2> is the volume average of v^2 in the model
//   cell.
// With true, these quantities change:
// - each number density and each mass density, and thus each opacity and each rate that depends on them;
// - the Sobolev optical depth of a line, tau = (B_lu n_l - B_ul n_u) (h c / 4 pi) t / gamma, because the comoving
//   velocity gradient of a relativistic homologous flow is gamma / t in each direction (Jeffery 1995, ApJ, 440,
//   810-814, doi:10.1086/175315). The detailed line estimators of DETAILED_LINE_ESTIMATORS_ON use the same time;
// - the adiabatic cooling rate 3 p gamma / t, and the time interval of NLTE_TIME_DEPENDENT_FIRST_TIMESTEP, which is a
//   factor gamma shorter;
// - the decays and their energy release, which are slower by a factor gamma in the rest frame;
// - the collisional energy loss of the non-thermal particles of PARTICLE_THERMALISATION_SCHEME;
// - the gamma-ray optical depth of the WOLLAEGER and the GUTTMAN schemes, which also gets the Doppler factor. The
//   density and the Doppler factor are then those at the midpoint of the path in each cell. The random directions of
//   GUTTMAN are then isotropic in the comoving frame;
// - the grey optical depth that selects the thick cells, and the column grey_depth of the estimator files. Both are a
//   factor gamma lower, because the estimate multiplies the comoving density by the distance in the rest frame.
// The densities of model.txt stay densities in the rest frame at the snapshot time, so the masses do not change. The
// decays start at the snapshot time. The number densities in the estimator files and in the nlte files are comoving
// densities, so their product with the volume in the rest frame is a factor gamma too low. The analytic powers in
// deposition.out are the comoving energy per time in the rest frame. The BARNES schemes use the time in the rest frame
// for both values.
// True needs USE_RELATIVISTIC_DOPPLER_SHIFT.
constexpr bool USE_COMOVING_DENSITY_AND_PROPER_TIME;

// Use the comoving path length in the path-length estimators of the r-packets. A path ds in the rest frame has the
// length D ds in the comoving frame, with the Doppler factor D = nu_cmf / nu_rf. The mean intensity is then
// J = sum(e_cmf D ds) / (4 pi V dt), because V dt has the same value in both frames. The r-packets see the comoving
// opacity times D, so the estimated heating then agrees with the energy that the packets lose. The option applies to
// the estimators of:
// - J, nu J, and the bins of the radiation field;
// - the free-free heating and the bound-free heating;
// - the photoionisation rates.
// The option does not change the estimators of DETAILED_LINE_ESTIMATORS_ON. They use the time of the Sobolev optical
// depth, so the excitation rates agree with the absorptions of the packets. J of these lines is exact only with
// USE_COMOVING_DENSITY_AND_PROPER_TIME true.
// With the value false, the sum has the path ds of the rest frame. J is then too large by a term of order v/c where the
// radiation flows outwards in the comoving frame. Equation 152 of Noebauer & Sim (2019), Living Reviews in
// Computational Astrophysics, 5, 1, doi:10.1007/s41115-019-0004-9 has the comoving energy and path length.
constexpr bool RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH;

// Select how sn3d samples the frequency of a free-bound photon. The distribution is the energy-weighted
// emissivity sigma_bf(nu) nu^3 exp(-h (nu - nu_edge) / (k T_e)) on the range of the photoionisation cross-section
// table.
// - false: sn3d divides the table range into NPHIXSPOINTS equal frequency bins. It selects a bin with integrals of
//   the emissivity from the numerical integrator, and takes a uniform frequency inside the bin. Where a bin is
//   wider than k T_e / h, the emissivity falls steeply inside the bin, and the mean photon energy is then too high.
// - true: sn3d selects an interval of the table with the analytic integral of the emissivity over each interval,
//   and inverts the same integral inside the interval. The integral is analytic because the cross section is
//   linear between two table points, or constant with PHIXS_CLASSIC_NO_INTERPOLATION. The samples then follow the
//   emissivity at each T_e.
constexpr bool FREEBOUND_NU_ANALYTIC_EMISSIVITY_INTEGRAL;

// Replace the macroatom with a thermalisation probability P for each bound-bound absorption, and a scattering
// with probability 1 - P. Every k-packet in a cell that is not thick then emits a blackbody spectrum weighted
// with the true absorption opacity. That opacity is the sum of P times the binned opacity, the free-free
// opacity, and the bound-free opacity of each continuum times 1 - nu_edge / nu. The code therefore computes the
// binned opacities also without RPKT_USE_BINNED_OPACITIES. A thick cell samples a plain Planck function.
//
// The thermal balance has no term for this line thermalisation, so a nonzero P needs LTE timesteps only: sn3d
// stops if num_lte_timesteps of input.txt is below the number of timesteps.
// No value keeps the macroatom.
constexpr std::optional<float> RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY;

// Emit the line part of the thermal emission of a cell that is not thick at the frequencies of the lines, instead of
// at a uniform frequency within each wavelength bin. This needs a nonzero RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY
// and, with RPKT_USE_BINNED_OPACITIES, the EXPANSION weight of BINNED_OPACITY_LINE_WEIGHT. In the Sobolev
// approximation, a line i with the frequency nu_i emits
// j_i = B_nu(nu_i, T_e) (1 - exp(-tau_i)) nu_i / (c t)
// per unit volume, time, and solid angle (Fontes, Fryer, Hungerford, Wollaeger & Korobkin 2020, MNRAS, 493,
// 4143-4171, doi:10.1093/mnras/staa485, appendix B3). The factor 1 - exp(-tau_i) is also the fraction that the line
// absorbs from a packet that crosses it, so the emission and the absorption of each line are in balance.
//
// The thermal emission of a bin is the sum of these terms over its lines, times
// RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY, plus the continuum term of the bin. sn3d selects a bin from the
// cumulative of these sums. In the bin, it selects the continuum with the probability of the continuum term, and then
// a uniform frequency within the bin. Otherwise it selects a line with a probability proportional to its term j_i, and
// emits the packet at the frequency of that line. The emission type and the true emission type of the packet are then
// the index of the line. THERMAL_EMISSION_LINES_PER_SEGMENT describes the two methods that select the line.
//
// The packet starts after the line that emitted it in the line list, so it cannot interact with that line again. With
// RPKT_USE_BINNED_OPACITIES, the packet passes the rest of the bin of that line one line at a time, with the Sobolev
// optical depth of each line at its resonance. The packet keeps this line position over a cell boundary and over the
// end of a timestep. When the packet is past the red edge of the bin, the bin walk uses the binned opacities again.
// The Sobolev optical depths of the thermal emission are those at the middle of the timestep, as in the binned
// opacities.
//
// With false, the frequency is uniform within the bin, and the Planck function of each bin has its value at the
// middle of the bin.
constexpr bool THERMAL_EMISSION_AT_LINE_FREQUENCIES;

// The number of lines in each segment of the segment table of THERMAL_EMISSION_AT_LINE_FREQUENCIES. The lines of
// each wavelength bin form segments of this many lines in the order of the line list. The last segment of a bin can
// have fewer lines, so each bin with lines has at least one segment. For each non-empty cell, the grid update stores
// one float for each segment. The float is the fraction of the thermal line emission of the bin that is in the lines
// of the bin up to the end of the segment.
//
// The segment method selects a segment from these fractions with a binary search, and then reads only the lines of
// that segment. A smaller value makes each selection faster and the segment table larger. The segment table occupies
// 4 bytes for each segment of each non-empty cell, in the shared memory of each node. The number of segments of a
// cell is at most the number of lines over this value plus the number of bins.
//
// The rejection method proposes a line of the bin with an equal probability for each line. It accepts the proposal
// with the probability of the emission of the line over the largest line emission of the bin. The grid update also
// stores this largest emission. The method needs on average
// (number of lines in the bin) * (largest emission) / (summed emission) proposals. This number is small when many
// lines of the bin have a Sobolev optical depth far above 1.
//
// For each selection, sn3d uses the rejection method if 6 times this number of proposals is at most half of this
// value. If not, it uses the segment method. A proposal reads the line list at a random position, which takes about
// as long as 6 lines in sequence. The segment method reads about half of the lines of a full segment on average.
// Both methods select each line with the same probability, so the choice changes only the run time.
//
// Without THERMAL_EMISSION_AT_LINE_FREQUENCIES, this value has no effect.
constexpr int THERMAL_EMISSION_LINES_PER_SEGMENT;

// The grey opacity of a thick cell:
// - FEGROUP_APPROX: 0.1 cm^2/g times (0.9 X + 0.1) / (0.9 <X> + 0.1), where X is the initial Fe-group mass
//   fraction of the cell and <X> is the mean of the model;
// - TANAKA2020_ELECTRONFRAC: a fit to the electron fraction Y_e (Tanaka, Kato, Gaigalas & Kawaguchi 2020,
//   MNRAS, 496, 1369-1392, doi:10.1093/mnras/staa1576);
// - JUST2022_TEMP_LANTHANIDEFRAC: a fit to the temperature and the lanthanide fraction (Just, Kullmann,
//   Goriely, Bauswein, Janka & Collins 2022, MNRAS, 510, 2820-2840, doi:10.1093/mnras/stab3327). The code
//   recomputes this opacity at each timestep. The fraction is the sum of the mass fractions of the lanthanides and
//   the actinides that have a row in compositiondata.txt. A row with zero ions is sufficient.
constexpr RpktGreyType RPKT_GREY_TYPE;

// Keep one r-packet emission of each packet. Sample with equal probability from the emissions that set emissiontype.
// A scattering keeps emissiontype and does not enter the sample.
// The packet files get the count of these emissions (nemissiontype_updates) and these values of the sampled emission:
// - emissiontype;
// - absorptiontype;
// - absorptionfreq;
// - em_pos;
// - em_time.
// Each sample represents nemissiontype_updates emissions.
constexpr bool SAMPLE_RPKT_EMISSION;

// --- Virtual packets ---

// Enable the virtual packets that vpkt.txt sets up. This needs POL_ON. A GPU build does not support this
// option.
constexpr bool VPKT_ON;

// Write a line to the file vpackets/vpackets_<rank>.out for each emission or scattering of a real packet in a thin
// cell whose virtual packets escape in at least one observer direction of vpkt.txt. The line starts with the emission
// type, the true emission type, the absorption type, and the absorption frequency of the real packet. Then it holds
// the arrival time, the frequency, and the energy of the contribution to each direction. This needs VPKT_ON.
constexpr bool VPKT_WRITE_CONTRIBS;

// --- Binned opacities ---

// Use binned opacities instead of line-by-line opacities for the real packets in the cells that are not
// thick. Not compatible with VPKT_ON. The bins span 60 to 40000 Angstroms in steps of 20 Angstroms (see
// rpkt.h). A line outside this range adds to no bin, so the binned opacities give it no opacity.
constexpr bool RPKT_USE_BINNED_OPACITIES;

// Use binned opacities instead of line-by-line opacities for the virtual packets. Set BINNED_OPACITY_LINE_WEIGHT to
// LINEBINNED with this option. With a different weight, sn3d writes a warning to the log. LINEBINNED needs an
// RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY of zero or no value (see BINNED_OPACITY_LINE_WEIGHT). This needs
// VPKT_ON.
constexpr bool VPKT_USE_BINNED_OPACITIES;

// The line weight in the binned opacity of each wavelength bin of RPKT_USE_BINNED_OPACITIES,
// VPKT_USE_BINNED_OPACITIES, and RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY. A line with the Sobolev optical
// depth tau adds (lambda / delta_lambda) * weight to the sum of its bin:
// - EXPANSION: 1 - exp(-tau) (Eastman & Pinto 1993, ApJ, 412, 731-751, doi:10.1086/172957).
// - LINEBINNEDCAPPED: min(LINE_BINNED_CAPPED_TAU_MAX, tau), the line-binned opacity with a maximum for each
//   line.
// - LINEBINNED: tau, the line-binned opacity (Fontes, Fryer, Hungerford, Wollaeger & Korobkin 2020, MNRAS, 493,
//   4143-4171, doi:10.1093/mnras/staa485).
// With a nonzero RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY, LINEBINNEDCAPPED and LINEBINNED need
// RPKT_USE_BINNED_OPACITIES or THERMAL_EMISSION_AT_LINE_FREQUENCIES. A line-by-line r-packet absorbs the fraction
// 1 - exp(-tau) in each line, so the uniform thermal emission must then use EXPANSION. With
// THERMAL_EMISSION_AT_LINE_FREQUENCIES, the lines emit with the factor 1 - exp(-tau) for every weight, and the
// binned opacity of RPKT_USE_BINNED_OPACITIES must then use EXPANSION.
//
// For the virtual packets, LINEBINNED gives nearly the line-by-line optical depth of a bin that the packet fully
// crosses. EXPANSION gives a smaller optical depth for every line, and the largest difference for a line with
// tau > 1. LINEBINNEDCAPPED gives a smaller optical depth for a line with tau > LINE_BINNED_CAPPED_TAU_MAX.
constexpr BinnedOpacityLineWeight BINNED_OPACITY_LINE_WEIGHT;

// The maximum of the Sobolev optical depth tau of each line in the LINEBINNEDCAPPED weight, e.g. 1. It must be above
// zero. This value has an effect only with LINEBINNEDCAPPED.
constexpr double LINE_BINNED_CAPPED_TAU_MAX;

// --- Output files ---

// Write one combined file of all MPI ranks for each file type, instead of one file for each rank. The job folder then
// holds these files:
// - estimators_allranks.out;
// - nlte_allranks.out;
// - radfield_allranks.out;
// - macroatom_allranks.out, only with the constant LOG_MACROATOM in macroatom.cc. Each rank then keeps the
//   macroatom lines of a whole timestep in memory.
// At each timestep, each rank writes its text into a buffer, and rank 0 then writes the buffers in the order of the
// ranks. In a build with libzstd, each rank compresses its own buffer into one zstd frame. A combined file thus holds
// the timesteps in their order, and in each timestep the text of the ranks in their order.
// Without this option, each rank writes its own file, e.g. estimators_<rank>.out, and it writes its text directly
// into that file.
//
// The nlte, radfield, and macroatom files start with one header line. scripts/combine_allrank_out_files.py makes the
// same combined files from the files of the ranks.
constexpr bool WRITE_COMBINED_ALLRANK_OUT_FILES;
```
