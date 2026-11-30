// This file holds the rules between the compile-time options of artisoptions.h. A rule that also needs a constant of
// the code or a make option stays in its source file. docs/options.md lists each rule in the subsection of each option
// that its condition names.

#ifndef OPTION_RULES_H
#define OPTION_RULES_H

#include "artisoptions.h"
#include "constants.h"

// --- Packets and timesteps ---

// the hybrid timestep schemes need both values, and the other schemes need no value
static_assert(TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::LOGARITHMIC ||
                  TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::CONSTANT ||
                  (TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS.value_or(0.) > 0. &&
                   TIMESTEP_SIZE_TRANSITION_TIME_DAYS.value_or(0.) > 0.),
              "The hybrid timestep schemes need positive values of TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS "
              "and TIMESTEP_SIZE_TRANSITION_TIME_DAYS");
static_assert(TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::LOGARITHMIC_THEN_CONSTANT ||
                  TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::CONSTANT_THEN_LOGARITHMIC ||
                  (!TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS.has_value() &&
                   !TIMESTEP_SIZE_TRANSITION_TIME_DAYS.has_value()),
              "TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS and TIMESTEP_SIZE_TRANSITION_TIME_DAYS need a hybrid timestep "
              "scheme");

// --- Ionisation and excitation ---

static_assert(!NLTE_TIME_DEPENDENT_FIRST_TIMESTEP.has_value() || *NLTE_TIME_DEPENDENT_FIRST_TIMESTEP >= 0,
              "NLTE_TIME_DEPENDENT_FIRST_TIMESTEP must be zero or positive");

static_assert(NLTE_TE_NNE_RELTOL > 0.);

static_assert(STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING >= 1,
              "STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING must be 1 or more");
static_assert(STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING <
                  STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL,
              "STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING must be below "
              "STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL");

// --- Heating and cooling ---

// the photoionisation tables use the LTE factor at T_R, so the photoionisation rate would not agree with the heating
static_assert(!BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR is true");

// the two-level macro atom needs Boltzmann populations at T_e and a macro atom for the lines of the packets
static_assert(
    !COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS ||
        (COLLISIONAL_HEATING_FROM_LEVELPOPS && !LTEPOP_EXCITATION_USE_TJ &&
         !RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()),
    "COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS needs COLLISIONAL_HEATING_FROM_LEVELPOPS true, "
    "LTEPOP_EXCITATION_USE_TJ false, and no value of RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY");

// --- Radiation field and estimators ---

static_assert(RADFIELDBINS_T_E_SUPERBIN_NU_MAX >= RADFIELDBINS_NU_MAX,
              "The T_e superbin upper boundary must be greater than or equal to the upper boundary of the other bins");

static_assert(!DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP has a value");

// the photoionisation tables assume a Planck radiation field, so they cannot use the fits of the bins
static_assert(!MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value() || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when MULTIBIN_RADFIELD_FIRST_TIMESTEP has a value");

// the bin walk of RPKT_USE_BINNED_OPACITIES passes lines without the line estimators
static_assert(!DETAILED_LINE_ESTIMATORS_ON || !RPKT_USE_BINNED_OPACITIES,
              "DETAILED_LINE_ESTIMATORS_ON needs line-by-line r-packets");

// --- Non-thermal particles ---

static_assert(NT_MAX_AUGER_ELECTRONS == 0 || !NT_USE_VALENCE_IONPOTENTIAL,
              "Overriding the shell potential with the valence potential is not compatible with including Auger "
              "electrons, because the shell potential is used to calculate the energy of Auger electrons.");

// --- Gamma rays ---

// the analytic thermalisation schemes do not transport the gamma rays, so they use neither option
static_assert(
    GAMMA_THERMALISATION_SCHEME == GammaThermalisationScheme::FREQUENCYDEPENDENT ||
        (!GAMMA_USE_KAPPA_GREY.has_value() && !GAMMA_USE_XCOM_PHOTOION),
    "GAMMA_USE_KAPPA_GREY and GAMMA_USE_XCOM_PHOTOION need the FREQUENCYDEPENDENT GAMMA_THERMALISATION_SCHEME");

// the grey opacity replaces the photoelectric opacity of the XCOM table
static_assert(!GAMMA_USE_XCOM_PHOTOION || !GAMMA_USE_KAPPA_GREY.has_value(),
              "GAMMA_USE_XCOM_PHOTOION does nothing with a value of GAMMA_USE_KAPPA_GREY");

// --- Real packets ---

static_assert(!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() >= 0.,
              "RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY must be >= 0. if set");
static_assert(!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() <= 1.,
              "RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY must <= 1.0 if set");

static_assert(!POL_ON || DIPOLE,
              "DIPOLE must be true if POL_ON is true, because the Stokes parameters of an electron scattering use the "
              "dipole phase function");

// --- Virtual packets ---

static_assert(!VPKT_ON || POL_ON,
              "POL_ON must be true if VPKT_ON is true because vpkt needs stokes parameters to be tracked");

static_assert(!VPKT_ON || DIPOLE,
              "DIPOLE must be true if VPKT_ON is true, because a virtual packet uses the dipole phase function");

static_assert(!VPKT_WRITE_CONTRIBS || VPKT_ON, "VPKT_WRITE_CONTRIBS does nothing without VPKT_ON");

static_assert(!VPKT_USE_BINNED_OPACITIES || VPKT_ON, "VPKT_USE_BINNED_OPACITIES does nothing without VPKT_ON");

// --- Binned opacities ---

static_assert(!RPKT_USE_BINNED_OPACITIES || !VPKT_ON, "RPKT_USE_BINNED_OPACITIES is not compatible with VPKT_ON");

static_assert(LINE_BINNED_CAPPED_TAU_MAX > 0., "LINE_BINNED_CAPPED_TAU_MAX must be > 0");

#endif  // OPTION_RULES_H
