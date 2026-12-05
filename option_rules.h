// This file holds the rules between the compile-time options of artisoptions.h. A rule that also needs a constant of
// the code or a make option stays in its source file. docs/options.md shows the message of each rule in the subsection
// of each option that its condition names, so the message must name each of these options.

#ifndef OPTION_RULES_H
#define OPTION_RULES_H

#include "artisoptions.h"
#include "constants.h"

// --- Packets and timesteps ---

static_assert(TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::LOGARITHMIC ||
                  TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::CONSTANT ||
                  (TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS.value_or(0.) > 0. &&
                   TIMESTEP_SIZE_TRANSITION_TIME_DAYS.value_or(0.) > 0.),
              "TIMESTEP_SIZE_METHOD = LOGARITHMIC_THEN_CONSTANT or CONSTANT_THEN_LOGARITHMIC needs positive values of "
              "TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS and TIMESTEP_SIZE_TRANSITION_TIME_DAYS");
static_assert(TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::LOGARITHMIC_THEN_CONSTANT ||
                  TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::CONSTANT_THEN_LOGARITHMIC ||
                  (!TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS.has_value() &&
                   !TIMESTEP_SIZE_TRANSITION_TIME_DAYS.has_value()),
              "TIMESTEP_SIZE_METHOD = LOGARITHMIC or CONSTANT needs no value of TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS "
              "and no value of TIMESTEP_SIZE_TRANSITION_TIME_DAYS");

// --- Ionisation and excitation ---

static_assert(!NLTE_TIME_DEPENDENT_FIRST_TIMESTEP.has_value() || *NLTE_TIME_DEPENDENT_FIRST_TIMESTEP >= 0,
              "A value of NLTE_TIME_DEPENDENT_FIRST_TIMESTEP must be zero or more");

static_assert(NLTE_TE_NNE_RELTOL > 0., "NLTE_TE_NNE_RELTOL must be above zero");

static_assert(STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING >= 1,
              "STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING must be 1 or more");
static_assert(STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING <
                  STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL,
              "STRICT_POPULATION_CHECKING_INVERSION_FACTOR_PRINTOUT_WARNING must be below "
              "STRICT_POPULATION_CHECKING_INVERSION_FACTOR_SOLVER_FAIL");

// --- Heating and cooling ---

static_assert(!BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR is true. The "
              "photoionisation tables use the LTE factor at T_R, so their photoionisation rate does not agree with "
              "this heating");

static_assert(
    !COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS ||
        (COLLISIONAL_HEATING_FROM_LEVELPOPS && !LTEPOP_EXCITATION_USE_TJ &&
         !RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()),
    "COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS needs COLLISIONAL_HEATING_FROM_LEVELPOPS true, "
    "LTEPOP_EXCITATION_USE_TJ false, and no value of RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY. The two-level macro "
    "atom needs Boltzmann populations at T_e and a macro atom for the lines of the packets");

// --- Radiation field and estimators ---

static_assert(RADFIELDBINS_T_E_SUPERBIN_NU_MAX > RADFIELDBINS_NU_MAX,
              "RADFIELDBINS_T_E_SUPERBIN_NU_MAX must be above RADFIELDBINS_NU_MAX. The T_e superbin starts at "
              "RADFIELDBINS_NU_MAX, and it must have a width above zero");

static_assert(!DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP has a value");

static_assert(!MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value() || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when MULTIBIN_RADFIELD_FIRST_TIMESTEP has a value. The "
              "photoionisation tables assume a Planck radiation field, so they cannot use the fits of the bins");

static_assert(!DETAILED_LINE_ESTIMATORS_ON || !RPKT_USE_BINNED_OPACITIES,
              "DETAILED_LINE_ESTIMATORS_ON needs RPKT_USE_BINNED_OPACITIES false. The bin walk of the binned "
              "opacities passes the lines without the line estimators");

// --- Non-thermal particles ---

static_assert(NT_MAX_AUGER_ELECTRONS == 0 || !NT_USE_VALENCE_IONPOTENTIAL,
              "NT_USE_VALENCE_IONPOTENTIAL needs NT_MAX_AUGER_ELECTRONS = 0. The code calculates the energy of an "
              "Auger electron from the potential of its shell");

// --- Gamma rays ---

static_assert(
    GAMMA_THERMALISATION_SCHEME == GammaThermalisationScheme::FREQUENCYDEPENDENT ||
        (!GAMMA_USE_KAPPA_GREY.has_value() && !GAMMA_USE_XCOM_PHOTOION),
    "GAMMA_USE_KAPPA_GREY and GAMMA_USE_XCOM_PHOTOION need GAMMA_THERMALISATION_SCHEME = FREQUENCYDEPENDENT. The "
    "analytic thermalisation schemes do not transport the gamma rays");

static_assert(!GAMMA_USE_XCOM_PHOTOION || !GAMMA_USE_KAPPA_GREY.has_value(),
              "GAMMA_USE_XCOM_PHOTOION needs no value of GAMMA_USE_KAPPA_GREY. The grey opacity replaces the "
              "photoelectric opacity of the XCOM table");

// --- Real packets ---

static_assert(!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() >= 0.,
              "A value of RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY must be zero or more");
static_assert(!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() <= 1.,
              "A value of RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY must be 1 or less");

static_assert(!POL_ON || DIPOLE,
              "DIPOLE must be true when POL_ON is true. The Stokes parameters of an electron scattering use the "
              "dipole phase function");

// --- Virtual packets ---

static_assert(!VPKT_ON || POL_ON,
              "POL_ON must be true when VPKT_ON is true. The virtual packets need the Stokes parameters");

static_assert(!VPKT_ON || DIPOLE,
              "DIPOLE must be true when VPKT_ON is true. A virtual packet uses the dipole phase function");

static_assert(!VPKT_WRITE_CONTRIBS || VPKT_ON, "VPKT_WRITE_CONTRIBS needs VPKT_ON");

static_assert(!VPKT_USE_BINNED_OPACITIES || VPKT_ON, "VPKT_USE_BINNED_OPACITIES needs VPKT_ON");

// --- Binned opacities ---

static_assert(!RPKT_USE_BINNED_OPACITIES || !VPKT_ON, "RPKT_USE_BINNED_OPACITIES must be false when VPKT_ON is true");

// expopac_linebinned_weights_permitted in rpkt.h has the same expression
static_assert(BINNED_OPACITY_LINE_WEIGHT == BinnedOpacityLineWeight::EXPANSION || RPKT_USE_BINNED_OPACITIES ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value_or(0.F) == 0.F,
              "BINNED_OPACITY_LINE_WEIGHT = LINEBINNEDCAPPED or LINEBINNED with a nonzero "
              "RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY needs RPKT_USE_BINNED_OPACITIES. A line-by-line r-packet "
              "absorbs the fraction 1 - exp(-tau) in each line, so its thermal emission needs the EXPANSION weight");

static_assert(LINE_BINNED_CAPPED_TAU_MAX > 0., "LINE_BINNED_CAPPED_TAU_MAX must be above zero");

#endif  // OPTION_RULES_H
