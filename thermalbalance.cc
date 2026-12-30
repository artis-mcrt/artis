// The electron thermal balance: computes the heating rates (bound-free, free-free, collisional
// deexcitation and recombination, and non-thermal) and solves heating = cooling for the electron temperature T_e
// of each cell.

#include "thermalbalance.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <optional>
#include <ranges>
#include <span>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <cstdint>

#include "toms748.h"
#pragma clang unsafe_buffer_usage end

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "globals.h"
#include "grid.h"
#include "integrator.h"
#include "kpkt.h"
#include "ltepop.h"
#include "macroatom.h"
#include "mpi_logging.h"
#include "nltepop.h"
#include "nonthermal.h"
#include "radfield.h"
#include "ratecoeff.h"
#include "sn3d.h"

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

namespace {

// Integrand to calculate the rate coefficient for bfheating. With
// BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR, the stimulated recombination factor is the factor of
// integrand_corrphotoioncoeff_custom_radfield() in ratecoeff.cc, so the photoionisation rate and the heating rate of a
// continuum agree. Otherwise it is the LTE value at T_R.
auto integrand_bfheatingcoeff(const double nu, const double nu_edge, const int nonemptymgi, const float T_R,
                              const float T_e, const double modified_departure_ratio,
                              const std::span<const float> photoion_xs) -> double {
  const float sigma_bf = photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu);

  if constexpr (BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR) {
    const double stimfactor = std::max(0., 1. - (modified_departure_ratio * exp(-HOVERKB * (nu - nu_edge) / T_e)));
    return sigma_bf * (1 - (nu_edge / nu)) * radfield::radfield(nu, nonemptymgi) * stimfactor;
  }
  return sigma_bf * (1 - (nu_edge / nu)) * radfield::radfield(nu, nonemptymgi) * (1 - exp(-HOVERKB * nu / T_R));
}

// Sum the thermal heating rate from collisional de-excitations over all levels of a single ion (the energy given
// to the thermal electron pool when bound electrons are collisionally de-excited).
//
// Level populations that are Boltzmann at T_e make this sum equal to the collisional excitation cooling, so the ion
// then has no net line cooling. With LTEPOP_EXCITATION_USE_TJ false, two groups of ions have such populations. The
// first group is the ions without NLTE levels. The second group is the ions of an element whose last NLTE solve in
// the cell fell back to LTE. With COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS, the term of the sum
// for each line of these ions is the energy flow of a two-level macro atom:
//   [n_l C_lu + (n_l B_lu - n_u B_ul) beta J_nu] dE C_ul / (beta A_ul + C_ul)
//
// The first factor is the rate of the excitations of the upper level by collisions and by the net absorption of
// radiation. C_ul / (beta A_ul + C_ul) is the probability of a collisional de-excitation. beta is the Sobolev escape
// probability of Kromer & Sim (2009), MNRAS, 398, 1809-1826, doi:10.1111/j.1365-2966.2009.15256.x, Section 3.5.2.
// The populations are the Boltzmann populations, as for the line opacity of the packets. The net cooling of a line is
// thus zero when J_nu is the Planck function at T_e. The term ignores the cascades through the other levels.
//
// The ions of an element with NLTE levels keep the sum before the first NLTE solve of the cell.
auto get_heating_ion_coll_deexc(const int nonemptymgi, const int element, const int ion, const float T_e,
                                const float clumpednne) -> double {
  const bool use_two_level_macro_atom =
      COLLISIONAL_HEATING_TWO_LEVEL_MACRO_ATOM_FOR_BOLTZMANN_LEVELPOPS &&
      (get_nlevels_excited_nlte(element, ion) == 0 || elem_nlte_solve_fell_back_to_lte(nonemptymgi, element));
  const double proper_time_since_explosion =
      globals::timesteps[globals::timestep].mid / grid::get_lorentz_factor(nonemptymgi);
  double C_deexc = 0.;
  const int nlevels = get_nlevels(element, ion);
  const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);

  // the two-level macro atom needs the population of the lower level of each line
  THREADLOCALONHOST std::vector<double> levelpops;
  if (use_two_level_macro_atom) {
    reserve_resize(levelpops, static_cast<size_t>(nlevels));
    for (int level = 0; level < nlevels; level++) {
      levelpops[level] = calculate_levelpop(nonemptymgi, element, ion, level);
    }
  }

  for (int level = 0; level < nlevels; level++) {
    const auto uniquelevelindex = ionuniquelevelindexstart + level;
    const double nnlevel =
        use_two_level_macro_atom ? levelpops[level] : calculate_levelpop(nonemptymgi, element, ion, level);
    const double epsilon_level = epsilon(uniquelevelindex);
    const double statweight = stat_weight(uniquelevelindex);

    // Collisional heating: deexcitation to same ionisation stage
    const auto alltrans_startdown = get_alltrans_startdown(uniquelevelindex);
    const int ndowntrans = get_ndowntrans(uniquelevelindex);
    for (int i = 0; i < ndowntrans; i++) {
      const auto alltransindex = alltrans_startdown + i;
      const int lower = globals::alltrans.targetlevelindex[alltransindex];
      const double epsilon_trans = epsilon_level - epsilon(ionuniquelevelindexstart + lower);
      const auto lower_statweight = stat_weight(ionuniquelevelindexstart + lower);
      const double C_ul =
          col_deexcitation_ratecoeff(T_e, clumpednne, epsilon_trans, statweight, lower_statweight, alltransindex);

      double collisional_deexcitation_rate_density = nnlevel * C_ul;  // [cm^-3 s^-1]
      if (use_two_level_macro_atom && C_ul > 0.) {
        const double A_ul = globals::alltrans.einstein_A[alltransindex];
        const double nu_trans = epsilon_trans / H;
        const double B_ul = CLIGHTSQUAREDOVERTWOH / pow3(nu_trans) * A_ul;
        const double B_lu = statweight / lower_statweight * B_ul;
        const double net_absorption_rate_density_over_beta_J_nu = (B_lu * levelpops[lower]) - (B_ul * nnlevel);
        const double tau_sobolev =
            net_absorption_rate_density_over_beta_J_nu * HCLIGHTOVERFOURPI * proper_time_since_explosion;
        // a thin line or an inverted population has the thin limit, as in rad_deexcitation_ratecoeff()
        const bool line_absorbs_radiation = tau_sobolev > 1e-100;
        const double beta = line_absorbs_radiation ? (-std::expm1(-tau_sobolev) / tau_sobolev) : 1.;
        const double net_absorption_rate_density =
            line_absorbs_radiation
                ? (net_absorption_rate_density_over_beta_J_nu * beta * radfield::radfield(nu_trans, nonemptymgi))
                : 0.;

        // n_l C_lu is equal to n_u C_ul for the Boltzmann populations
        const double upper_level_excitation_rate_density = (nnlevel * C_ul) + net_absorption_rate_density;
        collisional_deexcitation_rate_density = upper_level_excitation_rate_density * C_ul / (C_ul + (beta * A_ul));
        assert_testmodeonly(std::isfinite(collisional_deexcitation_rate_density) &&
                            collisional_deexcitation_rate_density >= 0.);
      }

      const double C = collisional_deexcitation_rate_density * epsilon_trans;
      C_deexc += C;
    }
  }
  return C_deexc;
}

// Return the heating rate [erg/s/cm^3] of the collisional (three-body) recombination to the levels of one ion. This is
// the inverse of the collisional ionisation cooling of the ion.
auto get_heating_ion_coll_recomb(const int nonemptymgi, const int element, const int ion, const float T_e,
                                 const float clumpednne) -> double {
  if (ion >= get_nions(element) - 1) {
    return 0.;
  }
  const int maxrecombininglevel = get_maxrecombininglevel(element, ion + 1);
  double C_recomb = 0.;
  for (int level = 0; level < get_nlevels_ionising(element, ion); level++) {
    for (int phixstargetindex = 0; phixstargetindex < get_nphixstargets(element, ion, level); phixstargetindex++) {
      const int upper = get_phixsupperlevel(element, ion, level, phixstargetindex);
      if (upper > maxrecombininglevel) {
        continue;
      }
      const double nnupper = calculate_levelpop(nonemptymgi, element, ion + 1, upper);
      const double epsilon_trans = get_phixs_threshold(element, ion, level, phixstargetindex);
      C_recomb +=
          nnupper * epsilon_trans *
          col_recombination_ratecoeff(T_e, clumpednne, element, ion + 1, level, phixstargetindex, epsilon_trans);
    }
  }
  return C_recomb;
}

// Calculate the heating rates for a given cell. Results are returned via the elements of the heatingrates data
// structure.
void calculate_heating_rates(const int nonemptymgi, const float T_e, const float clumpednne,
                             HeatingCoolingRates& heatingcoolingrates, const std::span<const double> bfheatingcoeffs) {
  double collisional_heating = 0.;

  double bfheating = 0.;

  for (int element = 0; element < get_nelements(); element++) {
    // every heating term of an absent element is zero
    if (grid::get_elem_numberdens(nonemptymgi, element) <= 0.) {
      continue;
    }
    const int nions = get_nions(element);
    if constexpr (COLLISIONAL_HEATING_FROM_LEVELPOPS) {
      for (int ion = 0; ion < nions; ion++) {
        collisional_heating += get_heating_ion_coll_deexc(nonemptymgi, element, ion, T_e, clumpednne) +
                               get_heating_ion_coll_recomb(nonemptymgi, element, ion, T_e, clumpednne);
      }
    }

    // Bound-free heating (renormalised analytical calculation)
    for (int ion = 0; ion < nions - 1; ion++) {
      const int nbflevels = get_nlevels_ionising(element, ion);
      const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
      for (int level = 0; level < nbflevels; level++) {
        const auto uniquelevelindex = ionuniquelevelindexstart + level;
        const double nnlevel = calculate_levelpop(nonemptymgi, element, ion, level);
        bfheating += nnlevel * bfheatingcoeffs[uniquelevelindex];
      }
    }
  }

  if constexpr (COLLISIONAL_HEATING_FROM_LEVELPOPS) {
    heatingcoolingrates.heating_collisional = collisional_heating;
  } else {
    // the Monte Carlo estimator of the collisional de-excitation and the collisional recombination
    heatingcoolingrates.heating_collisional = globals::colheatingestimator.at(nonemptymgi);
  }

  heatingcoolingrates.heating_bf = bfheating;
  heatingcoolingrates.heating_ff = globals::ffheatingestimator[nonemptymgi];
}

THREADLOCALONHOST CellWarningMarker ionisation_rates_max_passes_warned;

// Set the ionisation rates per ground level population of the elements without NLTE levels and without
// FORCE_SAHA_ION_BALANCE, at the T_e, the nne, and the populations that the cell holds now. Return the largest
// relative change of a rate, or no value if the function sets no rate.
auto set_gammaestimator_of_elements_without_nlte_levels(const int nonemptymgi) -> std::optional<double> {
  std::optional<double> max_relative_change_of_rates;
  for (int element = 0; element < get_nelements(); element++) {
    if (elem_has_nlte_levels(element) || FORCE_SAHA_ION_BALANCE(get_atomicnumber(element))) {
      continue;
    }
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions - 1; ion++) {
      const auto groundcontindex = get_groundcontindex(element, ion);
      if (groundcontindex < 0) {
        continue;
      }
      const ptrdiff_t ionestimindex =
          (static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground) + groundcontindex;
      const double previous_ionisation_rate_per_gspop = globals::gammaestimator[ionestimindex];
      const double ionisation_rate_per_gspop = calculate_iongamma_per_gspop(nonemptymgi, element, ion);
      globals::gammaestimator[ionestimindex] = ionisation_rate_per_gspop;
      const double larger_ionisation_rate_per_gspop =
          std::max(std::abs(ionisation_rate_per_gspop), std::abs(previous_ionisation_rate_per_gspop));
      const double relative_change_of_rate =
          larger_ionisation_rate_per_gspop > 0.
              ? std::abs(ionisation_rate_per_gspop - previous_ionisation_rate_per_gspop) /
                    larger_ionisation_rate_per_gspop
              : 0.;
      max_relative_change_of_rates = std::max(max_relative_change_of_rates.value_or(0.), relative_change_of_rate);
    }
  }
  return max_relative_change_of_rates;
}

// Solve the ion balance and nne of the cell at the T_e that the cell holds. The ionisation rates of an element without
// NLTE levels depend on nne and on the ion populations, and the ion balance gives nne and the ion populations. The
// function therefore repeats the rates and the ion balance until no rate changes by more than the accuracy of the nne
// solver. After max_ion_balance_passes passes, it keeps the last rates and writes a warning.
void calculate_ion_balance_nne_with_ionisation_rates(const int nonemptymgi) {
  // the same fractional accuracy as the nne solver find_converged_nne() in ltepop.cc
  constexpr double rates_fractional_accuracy = 1e-3;
  constexpr int max_ion_balance_passes = 10;

  for (int ion_balance_pass = 1;; ion_balance_pass++) {
    const auto max_relative_change_of_rates = set_gammaestimator_of_elements_without_nlte_levels(nonemptymgi);
    // The first pass needs an ion balance, because the populations of the cell belong to the previous T_e.
    if (ion_balance_pass > 1 && max_relative_change_of_rates.value_or(0.) <= rates_fractional_accuracy) {
      return;
    }
    calculate_ion_balance_nne(nonemptymgi);
    if (!max_relative_change_of_rates.has_value()) {
      // the ion balance uses no ionisation rate, so one pass is sufficient
      return;
    }
    if (ion_balance_pass >= max_ion_balance_passes) {
      if (ionisation_rates_max_passes_warned.is_first_occurrence(nonemptymgi)) {
        printlnlog(
            "[warning] T_e finder: cell {} timestep {}: the ionisation rates did not converge within {} passes of the "
            "ion balance (T_e {:g} [K], largest relative change of a rate {:g}; repeats suppressed)",
            grid::get_mgi_of_nonemptymgi(nonemptymgi), globals::timestep, max_ion_balance_passes,
            grid::Te_allcells[nonemptymgi], *max_relative_change_of_rates);
      }
      return;
    }
  }
}

// Residual (total heating minus total cooling) of the thermal balance equation, as a function of T_e.
// NB: this is not a pure function of T_e. Evaluating it stores T_e in the grid and re-solves the cell's
// ionisation balance, populations and nne at that temperature, so the cell is left in the state belonging
// to the last T_e passed in. call_T_e_finder() relies on this and re-evaluates at the final T_e.
// With LTEPOP_EXCITATION_USE_TJ false, the ionisation rates and the partition functions of the elements without
// NLTE levels depend on T_e. The function calculates both at every T_e, so the residual is a function of T_e only.
// The rates also depend on nne and on the ion populations, so the function repeats the rates and the ion balance
// (see calculate_ion_balance_nne_with_ionisation_rates()). An element with FORCE_SAHA_ION_BALANCE needs only the
// partition functions.
auto T_e_eqn_heating_minus_cooling(const double T_e, int nonemptymgi, const double t_current,
                                   HeatingCoolingRates& heatingcoolingrates, const std::span<double> bfheatingcoeffs)
    -> double {
  const auto T_e_float = static_cast<float>(T_e);

  // Set new T_e guess for the current cell and update populations
  grid::Te_allcells[nonemptymgi] = T_e_float;

  if constexpr (LTEPOP_EXCITATION_USE_TJ) {
    calculate_ion_balance_nne(nonemptymgi);
  } else {
    for (int element = 0; element < get_nelements(); element++) {
      if (!elem_has_nlte_levels(element)) {
        calculate_cellpartfuncts(nonemptymgi, element);
      }
    }
    calculate_ion_balance_nne_with_ionisation_rates(nonemptymgi);
  }

  const auto nne = grid::get_nne(nonemptymgi);
  const float clumpfactor = grid::get_clumpfactor(nonemptymgi);

  // Then calculate heating and cooling rates
  kpkt::calculate_cooling_rates(nonemptymgi, &heatingcoolingrates);
  if constexpr (BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR) {
    calculate_bfheatingcoeffs(nonemptymgi, bfheatingcoeffs);
  }
  calculate_heating_rates(nonemptymgi, T_e_float, clumpfactor * nne, heatingcoolingrates, bfheatingcoeffs);

  const auto ntlepton_frac_heating = nonthermal::get_nt_frac_heating(nonemptymgi);
  const auto ntlepton_dep = nonthermal::get_ntlepton_deposition_rate_density(nonemptymgi);
  const auto ntalpha_dep = heatingcoolingrates.dep_alpha;
  // spontaneous fission fragments deposit as pure heating via k-packets (like alpha particles)
  const auto ntspfission_dep = heatingcoolingrates.dep_spfission;
  heatingcoolingrates.heating_dep = (ntlepton_dep * ntlepton_frac_heating) + ntalpha_dep + ntspfission_dep;
  heatingcoolingrates.dep_frac_heating =
      ((ntalpha_dep + ntspfission_dep) > 0)
          ? heatingcoolingrates.heating_dep / (ntlepton_dep + ntalpha_dep + ntspfission_dep)
          : ntlepton_frac_heating;

  // Adiabatic cooling p dV/dt per unit volume. Homologous expansion gives V proportional to t^3, so this
  // reduces to 3p/t, but it is written out below in terms of the cell volume at tmin.
  const double nntot = get_nnion_tot(nonemptymgi) + nne;
  const double p = nntot * KB * T_e;  // ideal gas pressure in [erg/cm^3]
  const auto modelgridindex = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  const double volumetmin = grid::get_modelcell_assocvolume_tmin(modelgridindex);
  const double dV_on_dt = 3 * volumetmin / pow3(globals::tmin) * pow2(t_current);
  const double V = volumetmin * pow3(t_current / globals::tmin);
  // The proper time is t / gamma, so the rate per proper time is a factor gamma higher.
  heatingcoolingrates.cooling_adiabatic = p * dV_on_dt / V * grid::get_lorentz_factor(nonemptymgi);

  // Backward Euler time term of the thermal energy density U = 3/2 k_B n_tot T_e (see
  // NLTE_TIME_DEPENDENT_FIRST_TIMESTEP): (U_new - U_old) / dt, with the old electron density from the stored
  // ion fractions and the current element densities. The atom number per comoving volume stays constant, so
  // U_new - U_old = 3/2 k_B [n_tot (T_e - T_e_old) + T_e_old (nne - nne_old)].
  heatingcoolingrates.cooling_heatcapacity = 0.;
  if (const auto dt = get_time_dependent_dt(nonemptymgi, globals::timestep); dt.has_value()) {
    const double T_e_old = Te_prev_allcells[nonemptymgi];
    const double nne_old = get_nne_prev(nonemptymgi);
    heatingcoolingrates.cooling_heatcapacity =
        1.5 * KB * ((nntot * (T_e - T_e_old)) + (T_e_old * (nne - nne_old))) / *dt;
  }

  return heatingcoolingrates.get_total_heating() - heatingcoolingrates.get_total_cooling();
}

}  // anonymous namespace

// Compute the bound-free (photoionisation) heating coefficient for one level's photoionisation target by
// integrating the heating integrand over the cross-section's frequency range for the cell's radiation field.
auto calculate_bfheatingcoeff(const int element, const int ion, const int level, const int phixstargetindex,
                              const int nonemptymgi) -> double {
  const double epsrel = 1e-3;

  const double E_threshold = get_phixs_threshold(element, ion, level, phixstargetindex);

  const double nu_threshold = (1. / H) * E_threshold;
  const double nu_max_phixs = nu_threshold * last_phixs_nuovernuedge;  // nu of the uppermost point in the phixs table
  const auto photoion_xs = get_phixs_table(element, ion, level);
  const auto T_R = grid::TR_allcells[nonemptymgi];
  const auto T_e = grid::Te_allcells[nonemptymgi];
  const double modified_departure_ratio =
      BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR
          ? calculate_modified_departure_ratio(nonemptymgi, element, ion, level, phixstargetindex, false)
          : 1.;
  auto bfheating = ratecoeff_integrator(
      [&](const double nu) {
        return integrand_bfheatingcoeff(nu, nu_threshold, nonemptymgi, T_R, T_e, modified_departure_ratio, photoion_xs);
      },
      nu_threshold, nu_max_phixs, epsrel);

  bfheating *= FOURPI * get_phixsprobability(element, ion, level, phixstargetindex);

  return bfheating;
}

// Split the heating and the cooling rate of a cell into the contribution of each ion. The thermal balance
// solver needs only the totals, so this runs once for each cell after the solution, with the T_e and the
// populations that the solver ended with. WRITE_ION_HEATING_COOLING_RATES writes the result to the
// estimators file.
void calculate_ion_heating_cooling_rates(const int nonemptymgi, HeatingCoolingRates& heatingcoolingrates,
                                         const std::span<const double> bfheatingcoeffs) {
  if constexpr (!WRITE_ION_HEATING_COOLING_RATES) {
    return;
  }

  const auto nincludedions = get_includedions();
  const auto T_e = grid::Te_allcells[nonemptymgi];
  const auto clumpednne = grid::get_clumpfactor(nonemptymgi) * grid::get_nne(nonemptymgi);

  heatingcoolingrates.heating_bf_ion.assign(nincludedions, 0.);
  heatingcoolingrates.heating_ff_ion.assign(nincludedions, 0.);
  heatingcoolingrates.cooling_ff_ion.assign(nincludedions, 0.);
  heatingcoolingrates.cooling_fb_ion.assign(nincludedions, 0.);
  heatingcoolingrates.cooling_coll_ion.assign(nincludedions, 0.);
  if constexpr (COLLISIONAL_HEATING_FROM_LEVELPOPS) {
    heatingcoolingrates.heating_coll_ion.assign(nincludedions, 0.);
  }

  // The free-free heating rate comes from a Monte Carlo estimator that holds no per-ion information.
  // Each ion therefore gets the share that it has in the free-free opacity, which is proportional to
  // nnion * ioncharge^2 at the T_e of the cell (see calculate_chi_ffheat_nnionpart() in rpkt.cc).
  // heating_ff_ion holds these weights until the loop ends.
  double ffweight_sum = 0.;

  for (int uniqueionindex = 0; uniqueionindex < nincludedions; uniqueionindex++) {
    const auto [element, ion] = get_ionfromuniqueionindex(uniqueionindex);

    // Bound-free heating. The continuum belongs to the lower ion of the pair, as in
    // calculate_heating_rates(), so the top ion of each element gets no contribution.
    if (ion < (get_nions(element) - 1)) {
      const int nbflevels = get_nlevels_ionising(element, ion);
      const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
      double bfheating_ion = 0.;
      for (int level = 0; level < nbflevels; level++) {
        bfheating_ion +=
            calculate_levelpop(nonemptymgi, element, ion, level) * bfheatingcoeffs[ionuniquelevelindexstart + level];
      }
      heatingcoolingrates.heating_bf_ion[uniqueionindex] = bfheating_ion;
    }

    if constexpr (COLLISIONAL_HEATING_FROM_LEVELPOPS) {
      heatingcoolingrates.heating_coll_ion[uniqueionindex] =
          get_heating_ion_coll_deexc(nonemptymgi, element, ion, T_e, clumpednne) +
          get_heating_ion_coll_recomb(nonemptymgi, element, ion, T_e, clumpednne);
    }

    const auto ioncooling = kpkt::calculate_ion_cooling_rates(nonemptymgi, element, ion);
    heatingcoolingrates.cooling_ff_ion[uniqueionindex] = ioncooling.ff;
    heatingcoolingrates.cooling_fb_ion[uniqueionindex] = ioncooling.fb;
    heatingcoolingrates.cooling_coll_ion[uniqueionindex] = ioncooling.collisional;

    const int ioncharge = get_ionstage(element, ion) - 1;
    const double ffweight = (ioncharge > 0) ? pow2(ioncharge) * get_nnion(nonemptymgi, element, ion) : 0.;
    heatingcoolingrates.heating_ff_ion[uniqueionindex] = ffweight;
    ffweight_sum += ffweight;
  }

  // give each ion its share of the free-free heating rate
  const double ffheating_per_weight = (ffweight_sum > 0.) ? (heatingcoolingrates.heating_ff / ffweight_sum) : 0.;
  for (auto& ffheating_ion : heatingcoolingrates.heating_ff_ion) {
    ffheating_ion *= ffheating_per_weight;
  }
}

// Calculate the bound-free heating coefficient of every level in a cell. With
// BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR, the stimulated recombination factor depends on T_e and on
// the populations, so the temperature solver calls this at every trial T_e. Otherwise the coefficients depend only on
// the radiation field, and solve_Te_nltepops() calls this once for each cell.
void calculate_bfheatingcoeffs(int nonemptymgi, std::span<double> bfheatingcoeffs) {
  assert_always(std::ssize(bfheatingcoeffs) == get_includedlevels());
  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      const int nlevels = get_nlevels(element, ion);
      const auto levels = std::ranges::iota_view{0, nlevels};
      std::for_each(EXEC_PAR levels.begin(), levels.end(), [&](const int level) {
        double bfheatingcoeff = 0.;
        const auto nphixstargets = get_nphixstargets(element, ion, level);
        for (int phixstargetindex = 0; phixstargetindex < nphixstargets; phixstargetindex++) {
          bfheatingcoeff += calculate_bfheatingcoeff(element, ion, level, phixstargetindex, nonemptymgi);
        }
        assert_always(std::isfinite(bfheatingcoeff));

        if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
          const auto uniquelevelindex = get_uniquelevelindex(element, ion, level);
          const int index_in_groundlevelcontestimator = globals::alllevels.closestgroundlevelcont[uniquelevelindex];
          if (index_in_groundlevelcontestimator >= 0) {
            bfheatingcoeff *=
                globals::bfheatingestimator[(static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground) +
                                            index_in_groundlevelcontestimator];
          }
        }
        bfheatingcoeffs[get_uniquelevelindex(element, ion, level)] = bfheatingcoeff;
      });
    }
  }
}

// Solve the thermal balance (heating = cooling) for the electron temperature T_e of a cell between MINTEMP and
// MAXTEMP, and store the result in the grid. If the residual has no sign change in that range, T_e gets the
// bound that the residual points to. The function then limits the change from the T_e before this call to a
// factor of two in each direction. solve_Te_nltepops() calls it once in each pass.
void call_T_e_finder(const int nonemptymgi, const double t_current, HeatingCoolingRates& heatingcoolingrates,
                     const std::span<double> bfheatingcoeffs) {
  const int modelgridindex = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  const double T_e_old = grid::Te_allcells[nonemptymgi];
  printlog("Finding T_e in cell {} at timestep {}...", modelgridindex, globals::timestep);

  const auto f_T_e = [&](double T_e) -> double {
    return T_e_eqn_heating_minus_cooling(T_e, nonemptymgi, t_current, heatingcoolingrates, bfheatingcoeffs);
  };

  const double f_T_min = f_T_e(MINTEMP);
  const double f_T_max = f_T_e(MAXTEMP);

  const bool invalid_values = (!std::isfinite(f_T_min) || !std::isfinite(f_T_max));

  double T_e{NAN};
  if (invalid_values) {
    T_e = MINTEMP;
    printlnlog(
        "[warning] call_T_e_finder: non-finite results in modelcell {} (T_R={:g}, W={:g}). T_e forced to be MINTEMP",
        modelgridindex, grid::TR_allcells[nonemptymgi], grid::W_allcells[nonemptymgi]);
  } else if (f_T_min * f_T_max < 0) {
    // a sign change over [MINTEMP, MAXTEMP] guarantees a root that the bracketing solver can find
    const auto maxit = 100U;
    constexpr double fractional_accuracy = 1e-3;

    // TOMS 748 (Alefeld, Potra & Shi 1995, ACM Trans. Math. Softw., 21, 327-344, doi:10.1145/210089.210111):
    // bracketing solver with inverse cubic interpolation, so it keeps the root bracketed like bisection
    // but converges superlinearly on the smooth part of the residual
    uintmax_t iternum = maxit;
    auto result = toms748_solve(f_T_e, MINTEMP, MAXTEMP, f_T_min, f_T_max, ftol<fractional_accuracy>, iternum);
    T_e = 0.5 * (result.first + result.second);
    if (iternum >= maxit) {
      printlnlog("[warning] call_T_e_finder: T_e did not converge within {} iterations. interval [{:g}, {:g}] [K]",
                 iternum, result.first, result.second);
    } else {
      printlnlog("after {} iterations, T_e = {:g} [K], interval [{:g}, {:g}] [K]", iternum, T_e, result.first,
                 result.second);
    }
  } else if (f_T_max < 0) {
    // Thermal balance equation always negative ===> T_e = T_min
    T_e = MINTEMP;
    printlnlog(
        "[warning] call_T_e_finder: cooling bigger than heating at lower T_e boundary {:g} in modelcell {} "
        "(T_R={:g},W={:g}). T_e forced to be MINTEMP",
        MINTEMP, modelgridindex, grid::TR_allcells[nonemptymgi], grid::W_allcells[nonemptymgi]);
  } else {
    // Thermal balance equation always positive ===> T_e = T_max
    T_e = MAXTEMP;
    printlnlog(
        "[warning] call_T_e_finder: heating bigger than cooling over the whole T_e range [{:g},{:g}] in modelcell {} "
        "(T_R={:g},W={:g}). T_e forced to be MAXTEMP",
        MINTEMP, MAXTEMP, modelgridindex, grid::TR_allcells[nonemptymgi], grid::W_allcells[nonemptymgi]);
  }

  if (T_e > 2 * T_e_old) {
    const double T_e_solved = T_e;
    T_e = std::min(2 * T_e_old, MAXTEMP);
    printlnlog(
        "T_e damping in cell {} at timestep {}: solver gave T_e {:g} [K], clamping the rise from the previous value "
        "{:g} [K] to {:g} [K]",
        modelgridindex, globals::timestep, T_e_solved, T_e_old, T_e);
  } else if (T_e < 0.5 * T_e_old) {
    const double T_e_solved = T_e;
    T_e = std::max(0.5 * T_e_old, MINTEMP);
    printlnlog(
        "T_e damping in cell {} at timestep {}: solver gave T_e {:g} [K], clamping the fall from the previous value "
        "{:g} [K] to {:g} [K]",
        modelgridindex, globals::timestep, T_e_solved, T_e_old, T_e);
  }

  // The final call stores T_e and sets the populations and the heating and cooling rates for it. The last trial
  // temperature can differ from the final T_e.
  T_e_eqn_heating_minus_cooling(T_e, nonemptymgi, t_current, heatingcoolingrates, bfheatingcoeffs);
}
