// The per-timestep grid update: for each nonempty model cell, normalises the Monte Carlo
// estimators collected during the previous timestep and solves for the new radiation field
// parameters, electron temperature, ion/level populations, and cooling rates.

#include "update_grid.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <ostream>
#include <print>
#include <span>
#include <string_view>
#include <utility>
#include <vector>

#include "anderson.h"
#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "decay.h"
#include "globals.h"
#include "grid.h"
#include "kpkt.h"
#include "ltepop.h"
#include "mpi_logging.h"
#include "nltepop.h"
#include "nonthermal.h"
#include "outputfilestream.h"
#include "radfield.h"
#include "ratecoeff.h"
#include "rpkt.h"
#include "thermalbalance.h"
#include "vpkt.h"

namespace {

// The accelerator of the outer NLTE/T_e iteration works on the state
// (log T_e, log nne, log nnion of each significant ion). The charge transfer reactions move population
// between two elements and hold nne, so a state of (log T_e, log nne) cannot see that mode. The ion
// populations of the state make it visible to the accelerator.
constexpr std::size_t ANDERSON_MAX_SIGNIFICANT_IONS = 16;
constexpr std::size_t ANDERSON_STATE_MAX_SIZE = 2 + ANDERSON_MAX_SIGNIFICANT_IONS;
// the depth of a state of this size is expensive and gives little, because the slow modes are few
constexpr std::size_t ANDERSON_MAX_DEPTH = 6;
using TeNneIonPopAccelerator = AndersonAccelerator<ANDERSON_STATE_MAX_SIZE, ANDERSON_MAX_DEPTH>;
constexpr std::size_t ANDERSON_DEPTH = NLTE_TE_NNE_USE_ANDERSON_ACCEL ? TeNneIonPopAccelerator::max_depth : 0;
static_assert(NLTE_TE_NNE_RELTOL > 0.);

// A significant ion: an ion that holds at least NLTE_SIGNIFICANT_ION_FRACTION of the population of its
// element, and whose element has an NLTE solution in this cell. The accelerator carries the population
// of each of these ions in its state. An ion below that fraction moves no other population, and
// calculate_ion_balance_nne() replaces the populations of every element without an NLTE solution at
// each pass.
struct SignificantIon {
  int element;
  int ion;
  auto operator==(const SignificantIon&) const -> bool = default;
};

// Collect the significant ions of the cell, in the order of the element index and then of the ion
// index. The order is fixed, so a run gives the same state on every repeat.
void collect_significant_ions(const int nonemptymgi, std::vector<SignificantIon>& significant_ions) {
  significant_ions.clear();
  for (int element = 0; element < get_nelements(); element++) {
    if (!elem_has_nlte_levels(element) || !elem_has_nlte_solution(nonemptymgi, element)) {
      continue;
    }
    const double nnelement = grid::get_elem_numberdens(nonemptymgi, element);
    if (!(nnelement > 0.)) {
      continue;
    }
    for (int ion = 0; ion < get_nions(element); ion++) {
      if (significant_ions.size() >= ANDERSON_MAX_SIGNIFICANT_IONS) {
        return;
      }
      if (get_nnion(nonemptymgi, element, ion) > NLTE_SIGNIFICANT_ION_FRACTION * nnelement) {
        significant_ions.push_back(SignificantIon{.element = element, .ion = ion});
      }
    }
  }
}

// Read the state of the accelerator out of the cell. The entries above the significant ions stay zero.
auto get_log_te_nne_ionpops(const int nonemptymgi, const std::vector<SignificantIon>& significant_ions)
    -> TeNneIonPopAccelerator::State {
  TeNneIonPopAccelerator::State state{};
  state[0] = std::log(grid::Te_allcells[nonemptymgi]);
  state[1] = std::log(grid::get_nne(nonemptymgi));
  for (std::size_t i = 0; i < significant_ions.size(); i++) {
    state[i + 2] = std::log(get_nnion(nonemptymgi, significant_ions[i].element, significant_ions[i].ion));
  }
  return state;
}

// Write the ion populations of the state into the cell, one element at a time. An ion outside the
// state keeps its population, except for the common factor that holds the element population.
void set_ionpops_from_log_state(const int nonemptymgi, const std::vector<SignificantIon>& significant_ions,
                                const TeNneIonPopAccelerator::State& state) {
  THREADLOCALONHOST std::vector<double> ion_factors;
  for (std::size_t i = 0; i < significant_ions.size();) {
    const int element = significant_ions[i].element;
    ion_factors.assign(get_nions(element), 1.);
    std::size_t i_end = i;
    while (i_end < significant_ions.size() && significant_ions[i_end].element == element) {
      const double nnion_now = get_nnion(nonemptymgi, element, significant_ions[i_end].ion);
      ion_factors[significant_ions[i_end].ion] = std::exp(state[i_end + 2]) / nnion_now;
      i_end++;
    }
    // a failure leaves the element as it was, and the read-back of the caller then holds the
    // populations that the cell really has
    nltepop_scale_ion_pops(nonemptymgi, element, ion_factors);
    i = i_end;
  }
}

std::vector<HeatingCoolingRates> heatingcoolingrates_thisrankcells;

void write_to_estimators_file(std::ostream& estimators_file, const int nonemptymgi, const int timestep,
                              const HeatingCoolingRates& heatingcoolingrates,
                              const decay::NucMassFracCoeffs& nuc_massfrac_coeffs) {
  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);

  const auto sys_time_start_write_estimators = std::chrono::steady_clock::now();

  const auto T_e = grid::Te_allcells[nonemptymgi];
  const auto nne = grid::get_nne(nonemptymgi);
  const auto Y_e = grid::get_electronfrac(nonemptymgi);

  // the titeration column is always 0 and stays for the readers of the file
  std::print(estimators_file, "timestep {} modelgridindex {} titeration 0 TR {:g} Te {:g} W {:g} TJ {:g}", timestep,
             mgi, grid::TR_allcells[nonemptymgi], T_e, grid::W_allcells[nonemptymgi], grid::TJ_allcells[nonemptymgi]);
  std::println(estimators_file, " grey_depth {:g} thick {} nne {:g} Ye {:g} tdays {:7.2f}",
               grid::grey_depth_allcells[nonemptymgi], static_cast<int>(grid::thick_allcells[nonemptymgi]), nne, Y_e,
               globals::timesteps[timestep].mid / DAY);

  if (globals::total_nlte_levels > 0) {
    nltepop_write_to_file(nonemptymgi, timestep);
  }

  // Write one line of per-ion values, e.g. "cooling_ff         Z=26  1: 3.242e-03  2: 1.171e-01". value_of_ion
  // gives the value of an ion index, and nions_towrite selects how many of this element's ions the line reports.
  const auto print_perion_line = [&estimators_file](const std::string_view label, const int element,
                                                    const int nions_towrite, const auto& value_of_ion) {
    std::print(estimators_file, "{:<18} Z={:2d}", label, get_atomicnumber(element));
    // add spaces for missing lowest ion stages to match other elements
    for (int ionstage = 1; ionstage < get_ionstage(element, 0); ionstage++) {
      std::print(estimators_file, "              ");
    }
    for (int ion = 0; ion < nions_towrite; ion++) {
      std::print(estimators_file, "  {}: {:9.3e}", get_ionstage(element, ion), value_of_ion(ion));
    }
    std::println(estimators_file);
  };

  // the value of an ion in an array that uniqueionindex indexes, e.g. the per-ion heating and cooling rates
  const auto value_of_uniqueion = [](const int element, const std::span<const double> values_allions) {
    return [element, values_allions](const int ion) { return values_allions[get_uniqueionindex(element, ion)]; };
  };

  // thread_local lets us reuse this allocation for every cell on each CPU thread
  THREADLOCALONHOST auto nuc_massfracs = std::vector<double>(decay::get_num_nuclides());
  decay::calc_cell_nuc_massfracs(nonemptymgi, nuc_massfrac_coeffs, nuc_massfracs);

  for (int element = 0; element < get_nelements(); element++) {
    if (grid::get_elem_massfrac(nonemptymgi, element) <= 0.) {  // skip elements with no abundance
      continue;
    }

    std::print(estimators_file, "populations        Z={:2d}", get_atomicnumber(element));
    const int nions = get_nions(element);
    if (nions > 0) {
      // add spaces for missing lowest ion stages to match other elements
      for (int ionstage = 1; ionstage < get_ionstage(element, 0); ionstage++) {
        std::print(estimators_file, "              ");
      }
    }
    double elpop = 0.;
    for (int ion = 0; ion < nions; ion++) {
      elpop += get_nnion(nonemptymgi, element, ion);
      std::print(estimators_file, "  {}: {:9.3e}", get_ionstage(element, ion), get_nnion(nonemptymgi, element, ion));
    }
    if (nions == 0) {
      elpop = grid::get_elem_numberdens(nonemptymgi, element);
    }
    std::print(estimators_file, "  SUM: {:9.3e}", elpop);

    decay::output_isotopic_densities(estimators_file, nonemptymgi, element, nuc_massfracs);

    if (nions == 0 || elpop <= 0.) {
      // dummy element for nuclear abundances only
      continue;
    }

    print_perion_line("gamma_R", element, nions - 1,
                      [&](const int ion) { return calculate_iongamma_per_ionpop(nonemptymgi, element, ion, false); });

    // if we have bound-free estimators, we might want to compare how gamma_R would be if we used the radiation field
    // model instead
    if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
      print_perion_line("gamma_R_integral", element, nions - 1,
                        [&](const int ion) { return calculate_iongamma_per_ionpop(nonemptymgi, element, ion, true); });
    }

    if (NT_SCHEME != NonThermalScheme::NT_OFF) {
      print_perion_line("gamma_NT", element, nions - 1,
                        [&](const int ion) { return nonthermal::nt_ionisation_ratecoeff(nonemptymgi, element, ion); });
    }

    // a cell that gets no thermal balance solution, e.g. a grey cell, has no per-ion rates to report
    if (WRITE_ION_HEATING_COOLING_RATES && !heatingcoolingrates.cooling_ff_ion.empty()) {
      // the bound-free terms belong to the lower ion of each continuum, so the top ion has none
      print_perion_line("heating_bf", element, nions - 1,
                        value_of_uniqueion(element, heatingcoolingrates.heating_bf_ion));
      if constexpr (COLLISIONAL_HEATING_FROM_LEVELPOPS) {
        print_perion_line("heating_coll", element, nions,
                          value_of_uniqueion(element, heatingcoolingrates.heating_coll_ion));
      }
      print_perion_line("heating_ff", element, nions, value_of_uniqueion(element, heatingcoolingrates.heating_ff_ion));
      print_perion_line("cooling_ff", element, nions, value_of_uniqueion(element, heatingcoolingrates.cooling_ff_ion));
      print_perion_line("cooling_fb", element, nions - 1,
                        value_of_uniqueion(element, heatingcoolingrates.cooling_fb_ion));
      print_perion_line("cooling_coll", element, nions,
                        value_of_uniqueion(element, heatingcoolingrates.cooling_coll_ion));
    }

    if (USE_LUT_PHOTOION && globals::nbfcontinua_ground > 0) {
      // write one line with the value of each ion that has a ground-level continuum
      const auto print_groundcont_line = [&](const std::string_view label, const auto& values_groundcont_allcells) {
        std::print(estimators_file, "{:<18} Z={:2d}", label, get_atomicnumber(element));
        for (int ion = 0; ion < nions - 1; ion++) {
          const int groundcontindex = get_groundcontindex(element, ion);
          if (groundcontindex >= 0) {
            std::print(estimators_file, "  {}: {:9.3e}", get_ionstage(element, ion),
                       values_groundcont_allcells[(static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground) +
                                                  groundcontindex]);
          }
        }
        std::println(estimators_file);
      };
      print_groundcont_line("corrphotoionrenorm", globals::corrphotoionrenorm);
      // This line keeps its label for artistools. In a cell with a thermal balance, an element with NLTE levels or
      // with FORCE_SAHA_ION_BALANCE keeps the normalised Monte Carlo estimator here. For each other element, the grid
      // update replaces it with calculate_iongamma_per_gspop(), the analytic radiative and collisional ionisation rate
      // per ground level population. That rate includes corrphotoionrenorm (see iongamma_is_zero() in ratecoeff.cc).
      // In an LTE timestep and in a grey cell, every element keeps the normalised Monte Carlo estimator.
      print_groundcont_line("gammaestimator", globals::gammaestimator);
    }
  }

  // power densities in erg / s / cm^3. 'ana' means analytical at t_mid, i.e. the rates calculated from the nuclear
  // abundances and decay data, not from Monte Carlo events
  // leave out the particles of a decay type that no nuclide of the model has
  const bool any_alpha_decay = decay::decaytype_is_used(decay::DECAYTYPE_ALPHA);
  const bool any_betaminus_decay = decay::decaytype_is_used(decay::DECAYTYPE_BETAMINUS);
  const bool any_fission = decay::decaytype_is_used(decay::DECAYTYPE_SPONTFISSION);
  std::print(estimators_file, "emission_ana: gamma {:11.5e} positron {:11.5e}", heatingcoolingrates.eps_gamma_ana,
             heatingcoolingrates.eps_positron_ana);
  if (any_betaminus_decay) {
    std::print(estimators_file, " electron {:11.5e}", heatingcoolingrates.eps_electron_ana);
  }
  if (any_alpha_decay) {
    std::print(estimators_file, " alpha {:11.5e}", heatingcoolingrates.eps_alpha_ana);
  }
  if (any_fission) {
    std::print(estimators_file, " spfission {:11.5e}", heatingcoolingrates.eps_spfission_ana);
  }
  std::println(estimators_file);

  std::print(estimators_file, "deposition: gamma {:11.5e} positron {:11.5e}", heatingcoolingrates.dep_gamma,
             heatingcoolingrates.dep_positron);
  if (any_betaminus_decay) {
    std::print(estimators_file, " electron {:11.5e}", heatingcoolingrates.dep_electron);
  }
  if (any_alpha_decay) {
    std::print(estimators_file, " alpha {:11.5e}", heatingcoolingrates.dep_alpha);
  }
  if (any_fission) {
    std::print(estimators_file, " spfission {:11.5e}", heatingcoolingrates.dep_spfission);
  }
  std::println(estimators_file);

  // the first timestep of a resumed job has no thermal balance solution, so it has no rates to write
  if (!globals::simulation_continued_from_saved || timestep != globals::timestep_initial) {
    std::print(estimators_file,
               "heating: ff {:11.5e} bf {:11.5e} coll {:11.5e}       dep {:11.5e} heating_dep/total_dep {:.3f}\n",
               heatingcoolingrates.heating_ff, heatingcoolingrates.heating_bf, heatingcoolingrates.heating_collisional,
               heatingcoolingrates.heating_dep, heatingcoolingrates.dep_frac_heating);
    std::print(estimators_file, "cooling: ff {:11.5e} fb {:11.5e} coll {:11.5e} adiabatic {:11.5e}\n",
               heatingcoolingrates.cooling_ff, heatingcoolingrates.cooling_fb, heatingcoolingrates.cooling_collisional,
               heatingcoolingrates.cooling_adiabatic);
  }

  const auto write_estim_duration =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_write_estimators).count();
  if (write_estim_duration >= 1.) {
    printlnlog("writing estimators for timestep {} cell {} took {:.1f} seconds", timestep, mgi, write_estim_duration);
  }
}

// Estimate the largest relative error that remains after a pass of the iteration. The error after a linear contraction
// with the ratio r is change * r / (1 - r). The ratio is the change of this pass over the change of the previous pass,
// and each quantity has its own ratio. A small ratio can be a coincidence, so the minimum ratio of 0.5 keeps the
// estimate at or above the change. A quantity without a previous change gets the maximum ratio.
[[nodiscard]] auto get_remaining_error_estimate(const std::array<double, 3>& change,
                                                const std::array<double, 3>& change_prev) -> double {
  constexpr double min_contraction_ratio = 0.5;
  constexpr double max_contraction_ratio = 0.99;
  double error_estimate = 0.;
  for (std::size_t i = 0; i < change.size(); i++) {
    const double contraction_ratio =
        (change_prev[i] > 0.) ? std::clamp(change[i] / change_prev[i], min_contraction_ratio, max_contraction_ratio)
                              : max_contraction_ratio;
    error_estimate = std::max(error_estimate, change[i] * contraction_ratio / (1. - contraction_ratio));
  }
  return error_estimate;
}

// Return true if the last call of the T_e finder gave the final populations, so that its cooling rates stay valid.
auto solve_Te_nltepops(const int nonemptymgi, const int nts, HeatingCoolingRates& heatingcoolingrates) -> bool {
  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  bool cooling_rates_match_populations = false;
  THREADLOCALONHOST auto bfheatingcoeffs = std::vector<double>(get_includedlevels());
  if constexpr (!BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR) {
    // bfheating coefficients are needed for the T_e solver, but they only depend on the radiation field, which is
    // fixed during the iterations below
    printlog("calculate_bfheatingcoeffs for timestep {} cell {}...", nts, mgi);
    const auto sys_time_start_calculate_bfheatingcoeffs = std::chrono::steady_clock::now();

    calculate_bfheatingcoeffs(nonemptymgi, bfheatingcoeffs);
    const auto bfheating_duration =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_calculate_bfheatingcoeffs)
            .count();
    printlnlog("took {:.1f} seconds", bfheating_duration);
  }

  // Anderson acceleration of the outer iteration (see NLTE_TE_NNE_USE_ANDERSON_ACCEL). The state is
  // (log T_e, log nne, log nnion of each significant ion) as the element solves use it. Its map output is
  // known after the next T_e solve. The cell holds no NLTE solution before the first pass, so the
  // state starts with T_e and nne alone and takes the ions of the first solution.
  TeNneIonPopAccelerator anderson(ANDERSON_DEPTH, 2);
  // the buffers are thread-local, so every cell reuses them. The previous set starts empty, which is
  // the set of the state above.
  THREADLOCALONHOST std::vector<SignificantIon> significant_ions;
  THREADLOCALONHOST std::vector<SignificantIon> significant_ions_prev;
  significant_ions.clear();
  significant_ions_prev.clear();
  // the state that went into the element solves of the previous pass
  TeNneIonPopAccelerator::State log_state_applied{};
  // the relative changes of T_e, nne, and the significant level populations in the previous pass, for the error
  // estimate. A negative value is no sample.
  std::array<double, 3> change_prev{-1., -1., -1.};
  // the results of the previous pass, for the convergence test before the injection
  double fracdiff_nne_prev = 0.;
  double fracdiff_nnion_prev = 0.;
  double fracdiff_levelpop_prev = 0.;
  // the T_e that the finder gave in the previous pass. A negative value is no sample.
  double T_e_of_finder_prev = -1.;
  // the map changed, e.g. a significant ion entered or left a solved range: the history is useless,
  // and the next pass must reach the element solves
  bool map_changed = false;
  // a solved ion range of the previous pass changed. This is the part of map_changed that the charge
  // transfer rates of the other elements read, so it gets its own flag (see the convergence test).
  bool range_changed_prev = false;
  // a solved ion range changed in each of the last two element solves
  bool range_changed_in_two_passes = false;
  bool spencerfano_changed_prev = false;
  bool extra_range_sweep_used = false;
  double nne_per_ion_of_spencerfano_solution = 0.;
  // an element fell back to LTE, or left the LTE fallback, after the last Spencer-Fano solve
  bool lte_fallback_changed_after_spencerfano = false;
  // an element left the LTE fallback after the last Spencer-Fano solve
  bool element_left_lte_fallback_after_spencerfano = false;
  // the last pass is NLTE_TE_NNE_MAXITER, or a later pass after such a change in the last pass (see the end of the
  // loop)
  int last_nlte_iter = NLTE_TE_NNE_MAXITER;

  // the ion populations and the NLTE solution ranges of the previous iteration, for the charge
  // transfer convergence test. The buffers are thread-local, so every cell reuses them.
  THREADLOCALONHOST std::vector<double> nnion_prev;
  THREADLOCALONHOST std::vector<std::pair<int, int>> nlte_solution_prev;

  for (int nlte_iter = 0; nlte_iter <= last_nlte_iter; nlte_iter++) {
    const auto sys_time_start_spencerfano = std::chrono::steady_clock::now();
    bool spencerfano_changed = false;
    // The level populations of an element that left the LTE fallback come from a solve without its non-thermal
    // excitation rates. The excitation list of this pass can hold its transitions, so this pass must reach the
    // element solves.
    const bool element_left_lte_fallback_in_previous_pass = NT_SCHEME == NonThermalScheme::NT_SPENCERFANO &&
                                                            COLLISIONAL_HEATING_FROM_LEVELPOPS &&
                                                            element_left_lte_fallback_after_spencerfano;
    if (NT_SCHEME == NonThermalScheme::NT_SPENCERFANO) {
      // SF solution depends on the ionisation balance, and weakly on nne
      spencerfano_changed =
          nonthermal::solve_spencerfano(nonemptymgi, nts, nlte_iter, lte_fallback_changed_after_spencerfano);
      lte_fallback_changed_after_spencerfano = false;
      element_left_lte_fallback_after_spencerfano = false;
    }
    // Two consecutive passes with a new non-thermal solution solve the same equations, so their changes are samples of
    // the same contraction.
    bool change_is_contraction_sample = !map_changed && (!spencerfano_changed || spencerfano_changed_prev);
    spencerfano_changed_prev = spencerfano_changed;
    // a new non-thermal solution after the first pass also changes the map
    map_changed = map_changed || (spencerfano_changed && nlte_iter > 0);
    if (map_changed) {
      anderson.reset();
    }
    bool spencerfano_nne_per_ion_changed = false;
    if (spencerfano_changed) {
      const double nne_per_ion = grid::get_nne(nonemptymgi) / get_nnion_tot(nonemptymgi);
      spencerfano_nne_per_ion_changed =
          nlte_iter > 0 && fabs((nne_per_ion_of_spencerfano_solution / nne_per_ion) - 1.) > NLTE_TE_NNE_RELTOL;
      nne_per_ion_of_spencerfano_solution = nne_per_ion;
    }
    const auto duration_solve_spencerfano =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_spencerfano).count();

    const auto sys_time_start_partfuncs = std::chrono::steady_clock::now();
    // with LTEPOP_EXCITATION_USE_TJ false, the T_e finder calculates these partition functions at each trial T_e
    if constexpr (LTEPOP_EXCITATION_USE_TJ) {
      for (int element = 0; element < get_nelements(); element++) {
        if (!elem_has_nlte_levels(element)) {
          calculate_cellpartfuncts(nonemptymgi, element);
        }
      }
    }
    const auto duration_solve_partfuncs =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_partfuncs).count();

    const double prev_T_e = grid::Te_allcells[nonemptymgi];
    const auto sys_time_start_Te = std::chrono::steady_clock::now();

    // Find T_e as solution for thermal balance. The densities of the cell are at the mid time of timestep nts, so
    // the adiabatic cooling uses the same time.
    call_T_e_finder(nonemptymgi, globals::timesteps[nts].mid, heatingcoolingrates, bfheatingcoeffs);
    cooling_rates_match_populations = true;

    const auto duration_solve_T_e =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_Te).count();

    // The solver leaves the cell in the state of the T_e that it selected, so the totals above and the
    // per-ion rates below belong to the same populations. The element solves that follow change the
    // populations, so a later split would disagree with the totals. Each iteration overwrites the result
    // of the previous one, and the estimators file reports the last.
    calculate_ion_heating_cooling_rates(nonemptymgi, heatingcoolingrates, bfheatingcoeffs);

    if (globals::total_nlte_levels == 0) {
      // the last call of the T_e solver set the ion balance and nne for the final T_e
      printlnlog(
          "Grid solver cell {} timestep {}: time spent on: Spencer-Fano {:.1f}s, partfuncs/gamma {:.1f}s, T_e {:.1f}s",
          mgi, nts, duration_solve_spencerfano, duration_solve_partfuncs, duration_solve_T_e);
      break;  // no iteration is needed without nlte pops
    }

    const double fracdiff_T_e = fabs((grid::Te_allcells[nonemptymgi] / prev_T_e) - 1);
    const double fracdiff_T_e_of_finder =
        (T_e_of_finder_prev > 0.) ? fabs((grid::Te_allcells[nonemptymgi] / T_e_of_finder_prev) - 1) : fracdiff_T_e;
    T_e_of_finder_prev = grid::Te_allcells[nonemptymgi];
    bool test_convergence_after_element_solves = !NLTE_TE_NNE_USE_ANDERSON_ACCEL;

    if constexpr (NLTE_TE_NNE_USE_ANDERSON_ACCEL) {
      // log_state_solved holds T_e from the finder of this pass, and nne and the ion populations from
      // the element solves of the previous pass. It is the output of the map that log_state_applied
      // went into, so every component is a residual at the same state. A different set of significant ions
      // is a different state, so the history is cleared.
      collect_significant_ions(nonemptymgi, significant_ions);
      if (significant_ions != significant_ions_prev) {
        anderson.reset(significant_ions.size() + 2);
        significant_ions_prev = significant_ions;
        // the previous iterate belongs to the previous state, so this pass takes no step from it
        map_changed = map_changed || (nlte_iter > 0);
        // the changes of the previous pass also belong to the previous state, so the contraction
        // ratio of this pass and of the next pass must not compare across the two maps
        change_is_contraction_sample = false;
      }
      if (!change_is_contraction_sample) {
        change_prev = {-1., -1., -1.};
      }
      const auto log_state_solved = get_log_te_nne_ionpops(nonemptymgi, significant_ions);
      if (nlte_iter > 0) {
        // The grid held the injected state before this pass, so the changes are the residuals at that state. The T_e
        // residual holds the step of the accelerator, which does not contract. The estimate therefore uses the
        // change of the T_e of the finder between two passes.
        const std::array<double, 3> change{fracdiff_T_e_of_finder, fracdiff_nne_prev, fracdiff_levelpop_prev};
        const double error_estimate = get_remaining_error_estimate(change, change_prev);
        if (change_is_contraction_sample) {
          // the first pass starts from the state of the previous timestep, so its nne and level changes are no sample
          change_prev = (nlte_iter > 1) ? change : std::array<double, 3>{change[0], -1., -1.};
        }
        printlnlog("NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: estimated error {:g}", mgi, nts,
                   nlte_iter, error_estimate);

        // the test comes before the injection, so a cell that converges here keeps the plain map output
        // and the heating and cooling rates of its T_e. The charge transfer tests are from the previous
        // pass. A solved ion range that changes in two consecutive passes makes the estimate of the remaining
        // error useless, but the measured changes stay valid, so the cell converges on them alone. Without
        // this, a cell where the set of solved ions oscillates but the populations stay constant always reaches
        // NLTE_TE_NNE_MAXITER.
        const bool changes_converged = std::ranges::max(change) <= NLTE_TE_NNE_RELTOL &&
                                       fracdiff_T_e <= NLTE_TE_NNE_RELTOL && fracdiff_nnion_prev <= NLTE_TE_NNE_RELTOL;
        // The charge transfer rates of an element read the solved ion range of a partner element from
        // the last solve of that partner (see sum_reaction_list() in chargetransfer.cc). The elements
        // solve in order, so a pass that changed the range of a later element gave the earlier elements
        // the previous range. One more sweep gives those elements the new range. Only the first such
        // pass of the cell holds the convergence, because a range that oscillates would otherwise use
        // every pass of NLTE_TE_NNE_MAXITER.
        const bool hold_for_range_sweep =
            ENABLE_CHARGE_TRANSFER_REACTIONS && changes_converged && range_changed_prev && !extra_range_sweep_used;
        if (hold_for_range_sweep) {
          extra_range_sweep_used = true;
          printlnlog(
              "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: the changes converged, but a "
              "solution range changed. The solver makes one more sweep for the charge transfer rates.",
              mgi, nts, nlte_iter);
        }
        // a new non-thermal solution for an nne per ion that differs by more than the tolerance makes the
        // changes of the previous pass invalid, so the test moves after the element solves
        test_convergence_after_element_solves =
            !hold_for_range_sweep && changes_converged && spencerfano_nne_per_ion_changed;
        if (test_convergence_after_element_solves) {
          printlnlog(
              "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: the changes converged, but the "
              "new Spencer-Fano solution is for a different nne per ion. The convergence test comes after the NLTE "
              "solutions of this pass.",
              mgi, nts, nlte_iter);
        }
        // the last pass has no next pass, so its sweep also gets the test after the element solves
        test_convergence_after_element_solves =
            test_convergence_after_element_solves || (hold_for_range_sweep && nlte_iter == last_nlte_iter);
        if (!hold_for_range_sweep && !test_convergence_after_element_solves &&
            !element_left_lte_fallback_in_previous_pass && changes_converged &&
            (range_changed_in_two_passes || error_estimate <= NLTE_TE_NNE_RELTOL)) {
          printlnlog(
              "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: converged with tolerance {:g} "
              "(estimated error {:g}, T_e change {:g}, nne change {:g}, level population change {:g}, solved ion "
              "range changed in two passes {})",
              mgi, nts, nlte_iter, NLTE_TE_NNE_RELTOL, error_estimate, fracdiff_T_e, change[1], change[2],
              range_changed_in_two_passes ? 1 : 0);
          break;
        }
        if (nlte_iter == last_nlte_iter || map_changed) {
          // no injection and no history entry. The last pass completes the element solves at the T_e of
          // the finder, as the plain iteration does. The populations and nne then match the final T_e. On
          // a pass with a changed map, log_state_solved mixes the old and the new map, so it is not a
          // sample of either.
          log_state_applied = log_state_solved;
        } else {
          const auto log_state_next = anderson.next(log_state_applied, log_state_solved);
          const double T_e_next = std::exp(log_state_next[0]);
          const double nne_next = std::exp(log_state_next[1]);
          // the electron density cannot exceed the total electron density of the cell. The step away
          // from the map output cannot exceed twice the residual, because a nearly singular system
          // gives a large step with no information.
          double stepsq = 0.;
          double residualsq = 0.;
          for (std::size_t i = 0; i < significant_ions.size() + 2; i++) {
            stepsq += pow2(log_state_next[i] - log_state_solved[i]);
            residualsq += pow2(log_state_solved[i] - log_state_applied[i]);
          }
          // an ion population of the state cannot exceed the population of its element
          bool ion_pops_usable = true;
          for (std::size_t i = 0; i < significant_ions.size(); i++) {
            const double nnion_next = std::exp(log_state_next[i + 2]);
            const double nnelement = grid::get_elem_numberdens(nonemptymgi, significant_ions[i].element);
            ion_pops_usable =
                ion_pops_usable && std::isfinite(nnion_next) && nnion_next >= MINPOP && nnion_next <= nnelement;
          }
          // the electron density has the same floor as the ion balance, so the stored float stays positive
          const bool step_accepted = std::isfinite(T_e_next) && std::isfinite(nne_next) && T_e_next >= MINTEMP &&
                                     T_e_next <= MAXTEMP && nne_next >= MINNNE &&
                                     nne_next <= grid::get_nnetot(nonemptymgi) && ion_pops_usable &&
                                     stepsq <= 4. * residualsq;
          if (step_accepted) {
            grid::Te_allcells[nonemptymgi] = static_cast<float>(T_e_next);
            grid::set_nne(nonemptymgi, static_cast<float>(nne_next));
            set_ionpops_from_log_state(nonemptymgi, significant_ions, log_state_next);
            // the common factor of an element and a failed scaling both move the applied state away
            // from log_state_next, so the next residual uses the state that the cell really holds
            log_state_applied = get_log_te_nne_ionpops(nonemptymgi, significant_ions);
          } else {
            log_state_applied = log_state_solved;
          }
          printlnlog(
              "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: Anderson step {} with {} "
              "significant ions: T_e {:g} nne {:e} from the pass, T_e {:g} nne {:e} for the next pass",
              mgi, nts, nlte_iter, step_accepted ? "accepted" : "rejected", significant_ions.size(),
              std::exp(log_state_solved[0]), std::exp(log_state_solved[1]), grid::Te_allcells[nonemptymgi],
              grid::get_nne(nonemptymgi));
        }
      } else {
        log_state_applied = log_state_solved;
      }
    }

    // charge transfer conserves nne, so the nne convergence test cannot see a population exchange
    // between two elements. Keep the ion populations of this iteration and test them below. The
    // element solves run in sequence, so an element that falls back to LTE or loses an edge ion
    // late in the sweep has already supplied its rates to the partners that solved before it. Keep
    // the solution ranges as well, to force a new iteration when a significant ion enters or leaves
    // a range. The acceleration also needs this test, because such a change changes the map.
    if constexpr (grid::NLTE_TRACK_SOLUTION_RANGES) {
      nlte_solution_prev.resize(get_nelements());
      nnion_prev.resize(get_includedions());
      for (int element = 0; element < get_nelements(); element++) {
        if (!elem_has_nlte_levels(element)) {
          continue;
        }
        nlte_solution_prev[element] = get_nlte_solution_range(nonemptymgi, element);
        for (int ion = 0; ion < get_nions(element); ion++) {
          nnion_prev[get_uniqueionindex(element, ion)] = get_nnion(nonemptymgi, element, ion);
        }
      }
    }

    cooling_rates_match_populations = false;
    double fracdiff_levelpop = 0.;
    const auto sys_time_start_nltepops = std::chrono::steady_clock::now();
    for (int element = 0; element < get_nelements(); element++) {
      if (get_nions(element) > 0 && elem_has_nlte_levels(element)) {
        const bool element_was_in_lte_fallback = elem_nlte_solve_fell_back_to_lte(nonemptymgi, element);
        fracdiff_levelpop = std::max(fracdiff_levelpop, solve_nlte_pops_element(element, nonemptymgi, nts, nlte_iter));
        calculate_cellpartfuncts(nonemptymgi, element);
        if (element_was_in_lte_fallback != elem_nlte_solve_fell_back_to_lte(nonemptymgi, element)) {
          lte_fallback_changed_after_spencerfano = true;
          element_left_lte_fallback_after_spencerfano =
              element_left_lte_fallback_after_spencerfano || element_was_in_lte_fallback;
        }
      }
    }
    const auto duration_solve_nltepops =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_nltepops).count();

    const double nne_prev = grid::get_nne(nonemptymgi);
    calculate_ion_balance_nne(nonemptymgi);  // sets nne
    const auto fracdiff_nne = fabs((grid::get_nne(nonemptymgi) / nne_prev) - 1);

    // largest fractional change of the significant ion populations, which the charge transfer
    // reactions can move while nne stays constant
    double fracdiff_nnion = 0.;
    bool nlte_solution_changed = false;
    if constexpr (grid::NLTE_TRACK_SOLUTION_RANGES) {
      for (int element = 0; element < get_nelements(); element++) {
        if (!elem_has_nlte_levels(element)) {
          continue;
        }
        const double nnelement = grid::get_elem_numberdens(nonemptymgi, element);
        const auto range_before = nlte_solution_prev[element];
        const auto range_after = get_nlte_solution_range(nonemptymgi, element);
        for (int ion = 0; ion < get_nions(element); ion++) {
          const double nnion = get_nnion(nonemptymgi, element, ion);
          const double nnion_before = nnion_prev[get_uniqueionindex(element, ion)];
          if (std::max(nnion, nnion_before) <= (NLTE_SIGNIFICANT_ION_FRACTION * nnelement)) {
            continue;  // an ion without a significant population does not change the map
          }
          // a significant ion stage that appears from a zero population counts as a full change
          const double fracdiff = (nnion_before > 0.) ? fabs((nnion / nnion_before) - 1) : 1.;
          fracdiff_nnion = std::max(fracdiff_nnion, fracdiff);
          // a significant ion that enters or leaves the solved range changes the map. An element that
          // falls back to LTE, or returns from it, has a range of {-1, -1} on one side of the change.
          const auto in_range = [ion](const std::pair<int, int>& range) {
            return ion >= range.first && ion <= range.second;
          };
          if (in_range(range_before) != in_range(range_after)) {
            nlte_solution_changed = true;
          }
        }
      }
      printlnlog(
          "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: ion population fracdiff {:g}, NLTE "
          "solution range of a significant ion changed {}",
          mgi, nts, nlte_iter, fracdiff_nnion, nlte_solution_changed ? 1 : 0);
    }
    printlnlog(
        "NLTE solver mgi {} timestep {} iteration {}: time spent on: Spencer-Fano {:.1f}s, T_e {:.1f}s, NLTE "
        "populations {:.1f}s",
        mgi, nts, nlte_iter, duration_solve_spencerfano, duration_solve_T_e, duration_solve_nltepops);
    printlnlog(
        "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: prev_iter nne {:e}, new nne is {:e}, "
        "fracdiff {:g}, prev T_e {:g} new T_e {:g} fracdiff {:g}, level population fracdiff {:g}",
        mgi, nts, nlte_iter, nne_prev, grid::get_nne(nonemptymgi), fracdiff_nne, prev_T_e,
        grid::Te_allcells[nonemptymgi], fracdiff_T_e, fracdiff_levelpop);
    // The excitation list of the Spencer-Fano solution of this pass holds no transition of an element in the LTE
    // fallback. An element can fall back to LTE or leave the fallback in the element solves of this pass. The next
    // pass then solves the Spencer-Fano equation again.
    const bool excitation_list_has_stale_lte_fallback_state = NT_SCHEME == NonThermalScheme::NT_SPENCERFANO &&
                                                              COLLISIONAL_HEATING_FROM_LEVELPOPS &&
                                                              lte_fallback_changed_after_spencerfano;
    if constexpr (NLTE_TE_NNE_USE_ANDERSON_ACCEL) {
      // with the acceleration, the test before the element solves of the next pass uses these results
      fracdiff_nne_prev = fracdiff_nne;
      fracdiff_nnion_prev = fracdiff_nnion;
      fracdiff_levelpop_prev = fracdiff_levelpop;
    }
    range_changed_in_two_passes = nlte_solution_changed && range_changed_prev;
    range_changed_prev = nlte_solution_changed;
    map_changed = nlte_solution_changed;
    if (test_convergence_after_element_solves) {
      // without the charge transfer option and without the acceleration, the ion population test always
      // passes. A change of the solved ion range is not a test of its own. A change that moves no
      // population changes only the equations, and the ion population test measures every change that
      // it makes.
      const std::array<double, 3> change{fracdiff_T_e, fracdiff_nne, fracdiff_levelpop};
      bool changes_converged = std::ranges::max(change) <= NLTE_TE_NNE_RELTOL && fracdiff_nnion <= NLTE_TE_NNE_RELTOL;
      // with the acceleration, the test before the element solves holds the estimate of the remaining error
      if constexpr (!NLTE_TE_NNE_USE_ANDERSON_ACCEL) {
        if (!change_is_contraction_sample) {
          change_prev = {-1., -1., -1.};
        }
        const double error_estimate = get_remaining_error_estimate(change, change_prev);
        printlnlog("NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: estimated error {:g}", mgi, nts,
                   nlte_iter, error_estimate);
        // the first pass starts from the state of the previous timestep, so its change is no sample
        if (nlte_iter > 0 && change_is_contraction_sample) {
          change_prev = change;
        }
        // a solved ion range that oscillates makes the estimate useless, but the measured changes stay valid
        changes_converged = changes_converged && (range_changed_in_two_passes || error_estimate <= NLTE_TE_NNE_RELTOL);
      }
      if (changes_converged && !excitation_list_has_stale_lte_fallback_state) {
        // The charge transfer rates of an element read the solved ion range of a partner element
        // from the last solve of that partner (see sum_reaction_list() in chargetransfer.cc). The
        // elements solve in order, so a pass that changed the range of a later element gave the
        // earlier elements the previous range. One more sweep gives those elements the new range.
        // Without the acceleration, only the first such pass of the cell holds the convergence,
        // because a range that oscillates would otherwise use every pass. With the acceleration,
        // this test can hold again until the test before the element solves holds once.
        const bool hold_for_range_sweep =
            ENABLE_CHARGE_TRANSFER_REACTIONS && nlte_solution_changed && !extra_range_sweep_used;
        if (hold_for_range_sweep) {
          printlnlog(
              "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: the changes converged, but a "
              "solution range changed. The charge transfer rates need one more sweep.",
              mgi, nts, nlte_iter);
          // with the acceleration, only the test before the element solves sets the flag
          if constexpr (!NLTE_TE_NNE_USE_ANDERSON_ACCEL) {
            extra_range_sweep_used = true;
          }
        } else {
          printlnlog(
              "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: converged with tolerance {:g} (T_e "
              "change {:g}, nne change {:g}, level population change {:g}, solved ion range changed in two passes {})",
              mgi, nts, nlte_iter, NLTE_TE_NNE_RELTOL, fracdiff_T_e, fracdiff_nne, fracdiff_levelpop,
              range_changed_in_two_passes ? 1 : 0);
          break;
        }
      }
    }
    // The packets of the next propagation read the excitation list, so one more pass updates the list. An element can
    // change between the NLTE solution and the fallback in each pass, so the number of elements limits the extra
    // passes.
    if (nlte_iter == last_nlte_iter && excitation_list_has_stale_lte_fallback_state &&
        last_nlte_iter < NLTE_TE_NNE_MAXITER + get_nelements()) {
      last_nlte_iter++;
      printlnlog(
          "NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: an element fell back to LTE or left "
          "the LTE fallback after the Spencer-Fano solve of the last pass. The solver makes one more pass.",
          mgi, nts, nlte_iter);
    }
    if (nlte_iter == last_nlte_iter) {
      printlnlog(
          "[warning] NLTE (Spencer-Fano/Te/pops) solver mgi {} timestep {} iteration {}: failed to converge... "
          "Keeping solution from last iteration",
          mgi, nts, nlte_iter);
    }
  }

  if constexpr (NLTE_TIME_DEPENDENT_FIRST_TIMESTEP.has_value()) {
    nltepop_update_solution_time(nonemptymgi, nts);
  }
  // the estimators file keeps its cooling record format, so the heat-capacity term goes to the log
  const double kpkt_energy_factor = kpkt::set_radiative_energy_factor(nonemptymgi, heatingcoolingrates);
  printlnlog(
      "cell {} timestep {}: heat-capacity term of the thermal balance {:.5e} [erg/s/cm^3], k-packet energy factor "
      "{:.5f}",
      mgi, nts, heatingcoolingrates.cooling_heatcapacity, kpkt_energy_factor);
  return cooling_rates_match_populations;
}

void update_gamma_corrphotoionrenorm_bfheating_estimators(const int nonemptymgi, const double estimator_normfactor) {
  if constexpr (USE_LUT_PHOTOION) {
    const auto W = grid::W_allcells[nonemptymgi];
    const auto T_R = grid::TR_allcells[nonemptymgi];
    for (int element = 0; element < get_nelements(); element++) {
      const int nions = get_nions(element);
      for (int ion = 0; ion < nions - 1; ion++) {
        const int groundcontindex = get_groundcontindex(element, ion);
        if (groundcontindex < 0) {
          continue;
        }
        const ptrdiff_t ionestimindex =
            (static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground) + groundcontindex;

        globals::gammaestimator[ionestimindex] *= estimator_normfactor / H;

        // The packets skip the continua of an element that the cell does not contain, so its estimator holds no
        // contribution. Keep the factor 1 there. A factor of zero would also cancel the photoionisation of the
        // levels of other ions that use this slot as their closest ground-level continuum.
        if (grid::get_elem_massfrac(nonemptymgi, element) <= 0.) {
          globals::corrphotoionrenorm[ionestimindex] = 1.;
          continue;
        }

        // renormalisation factor of the MC photoionisation rate estimate over the analytic rate for the cell's
        // dilute-blackbody radiation field. In cold and/or dilute cells the analytic rate can underflow to zero
        // for high-threshold continua (and the ratio can overflow for subnormal denominators). Fall back to
        // no renormalisation (factor 1) there, matching the initialisation value and the LTE/grey-cell treatment,
        // so the uncorrected analytic LUT rate is used for such continua. This drops any positive MC estimator
        // for the continuum, but no finite factor could preserve it: get_corrphotoioncoeff multiplies this factor
        // by the same analytic rate, so the product stays zero wherever that rate still underflows.
        const double gammacorr_ana = W * get_corrphotoioncoeff_ana(element, ion, 0, 0, T_R);
        // a non-finite analytic rate or MC estimator would be an upstream bug, not an underflowing denominator
        assert_always(std::isfinite(gammacorr_ana));
        assert_always(std::isfinite(globals::gammaestimator[ionestimindex]));
        const double renorm = (gammacorr_ana > 0.) ? globals::gammaestimator[ionestimindex] / gammacorr_ana
                                                   : std::numeric_limits<double>::infinity();
        if (std::isfinite(renorm)) {
          globals::corrphotoionrenorm[ionestimindex] = renorm;
        } else {
          printlnlog(
              "[warning] update_grid cell {} timestep {} Z={} ionstage {}: gammaestimator {:g} cannot be "
              "renormalised by W * corrphotoioncoeff_ana = {:g} (W {:g}, T_R {:g}). Setting corrphotoionrenorm = 1 "
              "(no renormalisation)",
              grid::get_mgi_of_nonemptymgi(nonemptymgi), globals::timestep, get_atomicnumber(element),
              get_ionstage(element, ion), globals::gammaestimator[ionestimindex], gammacorr_ana, W, T_R);
          globals::corrphotoionrenorm[ionestimindex] = 1.;
        }
      }

      // the loop over all ions completes here, because get_corrphotoioncoeff() in the next loop reads the
      // corrphotoionrenorm of the closest ground-level continuum of any ion
    }
  }
  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions - 1; ion++) {
      // Reuse the gammaestimator array as temporary storage of the Gamma values during
      // the remaining part of the update_grid phase. Afterwards it is reset to record
      // the next timesteps gamma estimators.
      const int groundcontindex = get_groundcontindex(element, ion);
      if (groundcontindex < 0) {
        continue;
      }
      const ptrdiff_t ionestimindex =
          (static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground) + groundcontindex;

      // with LTEPOP_EXCITATION_USE_TJ false, the T_e finder calculates these rates during the solve
      if (LTEPOP_EXCITATION_USE_TJ && !elem_has_nlte_levels(element) &&
          !FORCE_SAHA_ION_BALANCE(get_atomicnumber(element))) {
        globals::gammaestimator[ionestimindex] = calculate_iongamma_per_gspop(nonemptymgi, element, ion);
      }

      if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
        globals::bfheatingestimator[ionestimindex] *= estimator_normfactor;
        // An element that the cell does not contain gives no contribution, as for corrphotoionrenorm above.
        if (grid::get_elem_massfrac(nonemptymgi, element) <= 0.) {
          globals::bfheatingestimator[ionestimindex] = 1.;
          continue;
        }
        // Now convert bfheatingestimator into the bfheating renormalisation coefficient used in
        // for the remaining part of update_grid. At the start of the next update_packets, it will be reset

        // as for corrphotoionrenorm above, the analytic bf heating coefficient can be exactly zero in cells where
        // the radiation field model gives no flux above a continuum's threshold (e.g. empty radfield bins), so
        // guard the renormalisation and fall back to no renormalisation (factor 1) if the ratio is not finite.
        // A positive MC estimator over a zero analytic coefficient is dropped: calculate_bfheatingcoeffs multiplies
        // this factor by per-level coefficients from the same radiation field model, which are then zero too, so
        // no finite factor could carry the estimator's contribution through.
        const double bfheatingcoeff_ground = calculate_bfheatingcoeff(element, ion, 0, 0, nonemptymgi);
        // a non-finite analytic coefficient or MC estimator would be an upstream bug, not an underflow
        assert_always(std::isfinite(bfheatingcoeff_ground));
        assert_always(std::isfinite(globals::bfheatingestimator[ionestimindex]));
        const double bfheatingrenorm = (bfheatingcoeff_ground > 0.)
                                           ? globals::bfheatingestimator[ionestimindex] / bfheatingcoeff_ground
                                           : std::numeric_limits<double>::infinity();
        if (std::isfinite(bfheatingrenorm)) {
          globals::bfheatingestimator[ionestimindex] = bfheatingrenorm;
        } else {
          printlnlog(
              "[warning] update_grid cell {} timestep {} Z={} ionstage {}: bfheatingestimator {:g} cannot be "
              "renormalised by bfheatingcoeff_ground = {:g}. Setting bfheating renormalisation factor = 1",
              grid::get_mgi_of_nonemptymgi(nonemptymgi), globals::timestep, get_atomicnumber(element),
              get_ionstage(element, ion), globals::bfheatingestimator[ionestimindex], bfheatingcoeff_ground);
          globals::bfheatingestimator[ionestimindex] = 1.;
        }
      }
    }
  }
}

void update_grid_cell(const int nonemptymgi, const int nts, const int nts_prev, const double tratmid,
                      const double deltat, HeatingCoolingRates& heatingcoolingrates) {
  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);

  const double deltaV =
      grid::get_modelcell_assocvolume_tmin(mgi) * pow3(globals::timesteps[nts_prev].mid / globals::tmin);
  const auto sys_time_start_update_cell = std::chrono::steady_clock::now();

  const auto tmid = globals::timesteps[nts].mid;

  if constexpr (USE_MICROCLUMPING) {
    const double rad_vel = grid::get_modelcell_mean_radial_pos_tmin(mgi) / globals::tmin;
    const float clumpfactor = MICROCLUMPING_FACTOR(tmid, rad_vel);

    grid::set_clumpfactor(nonemptymgi, clumpfactor);
  }

  const double estimator_normfactor = 1 / deltaV / deltat / globals::nprocs;
  const double estimator_normfactor_over4pi = (1. / (4 * PI)) * estimator_normfactor;
  bool cooling_rates_match_populations = false;

  if (nts == globals::timestep_initial) {
    // For the initial timestep, temperatures have already been assigned
    // either by trapped energy release calculation, or reading from gridsave file

    // a resumed job keeps the partition functions and populations of the gridsave file
    if (!globals::simulation_continued_from_saved) {
      // a new run has no estimators of the photoionisation rates, so the first ion balance uses the Saha equation
      grid::thick_allcells[nonemptymgi] = grid::CellThickness::THICK;
      for (int element = 0; element < get_nelements(); element++) {
        calculate_cellpartfuncts(nonemptymgi, element);
      }
      calculate_ion_balance_nne(nonemptymgi);
    }
  } else {
    // For all other timesteps temperature corrections have to be applied

    // we have to calculate the electron density
    // and all the level populations
    // Normalise estimators and make sure that they are finite. Then update T_R and W using the estimators.

    const auto sys_time_start_temperature_corrections = std::chrono::steady_clock::now();

    radfield::normalise_J(nonemptymgi, estimator_normfactor_over4pi);  // this applies normalisation to the fullspec J
    // this stores the factor that will be applied later for the J bins but not fullspec J
    radfield::set_J_normfactor(nonemptymgi, estimator_normfactor_over4pi);

    // lte_iteration is true for nts < globals::num_lte_timesteps
    if (globals::lte_iteration || grid::thick_allcells[nonemptymgi] == grid::CellThickness::THICK) {
      // LTE mode or grey mode (where temperature doesn't matter but is calculated anyway)

      const auto T_J = radfield::get_T_J_from_J(nonemptymgi);
      grid::TR_allcells[nonemptymgi] = T_J;
      grid::Te_allcells[nonemptymgi] = T_J;
      grid::TJ_allcells[nonemptymgi] = T_J;
      grid::W_allcells[nonemptymgi] = 1;
      radfield::invalidate_bin_fits(nonemptymgi);

      if constexpr (USE_LUT_PHOTOION) {
        std::ranges::fill(
            globals::corrphotoionrenorm.subspan(static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground,
                                                globals::nbfcontinua_ground),
            1.);
        // the Saha populations do not use these estimators, but the estimators file and the restart file do
        for (auto& gammaestimator : std::span{globals::gammaestimator}.subspan(
                 static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground, globals::nbfcontinua_ground)) {
          gammaestimator *= estimator_normfactor / H;
        }
      }

      // the Saha populations replace the NLTE solution. The partition functions must not read the
      // stale NLTE level populations. The charge transfer reactions must not read the stored ion
      // ranges of the last NLTE solve.
      nltepop_reset_cell(nonemptymgi);
      if constexpr (NT_SCHEME == NonThermalScheme::NT_SPENCERFANO) {
        if (nonthermal::set_axelrod_solution(nonemptymgi)) {
          printlnlog(
              "cell {} timestep {}: the cell uses LTE populations, so the Axelrod fractions replace its Spencer-Fano "
              "solution",
              grid::get_mgi_of_nonemptymgi(nonemptymgi), nts);
        }
      }
      for (int element = 0; element < get_nelements(); element++) {
        calculate_cellpartfuncts(nonemptymgi, element);
      }
      calculate_ion_balance_nne(nonemptymgi);
      // no thermal balance: the k-packets keep their full energy
      kpkt::reset_radiative_energy_factor(nonemptymgi);
    } else {
      // not lte_iteration and not a thick cell
      // non-pure-LTE timesteps with T_e from heating/cooling

      radfield::normalise_nuJ(nonemptymgi, estimator_normfactor_over4pi);

      globals::ffheatingestimator[nonemptymgi] *= estimator_normfactor;
      if constexpr (!COLLISIONAL_HEATING_FROM_LEVELPOPS) {
        globals::colheatingestimator[nonemptymgi] *= estimator_normfactor;
      }

      // With USE_LUT_PHOTOION, the renormalisation factors divide the Monte Carlo estimators by the analytic rates of
      // the W and T_R that the cell holds before fit_parameters(). Usually those values are the fit to the estimators
      // of the timestep before the previous timestep. With LTEPOP_EXCITATION_USE_TJ, the ion balance of an element
      // without NLTE levels uses the Gamma that the function below stores with the same W and T_R. The other rates, for
      // example those of the next propagation, multiply the factors by the rates of the new fit. A change of this order
      // changes the results.
      if constexpr (USE_LUT_PHOTOION) {
        update_gamma_corrphotoionrenorm_bfheating_estimators(nonemptymgi, estimator_normfactor);
      }

      // Get radiation field parameters (T_J, T_R, W, and bins if enabled) out of the
      // full-spectrum and binned J and nuJ estimators
      radfield::fit_parameters(nonemptymgi, nts);

      if constexpr (!USE_LUT_PHOTOION) {
        // the thermal balance multiplies the factor by the coefficient of the new fit, which must thus also give the
        // factor
        update_gamma_corrphotoionrenorm_bfheating_estimators(nonemptymgi, estimator_normfactor);
      }

      cooling_rates_match_populations = solve_Te_nltepops(nonemptymgi, nts, heatingcoolingrates);
    }
    const auto temperature_corrections_duration =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_temperature_corrections)
            .count();
    printlnlog("Temperature/NLTE solution for cell {} timestep {} took {:.1f} seconds", mgi, nts,
               temperature_corrections_duration);
  }

  // Check the temperature that the cell has ended up with for this timestep. This is done here rather
  // than where T_e is stored, because the T_e solver also stores the intermediate guesses that it
  // rejects, and those would be reported too.
  const auto T_e_cell = grid::Te_allcells[nonemptymgi];
  if (T_e_cell > 0.) {
    const double nu_peak_planck = 5.879e10 * T_e_cell;  // Wien's displacement law
    if (nu_peak_planck > NU_MAX_R || nu_peak_planck < NU_MIN_R) {
      printlnlog(
          "[warning] cell {} timestep {}: B_planck(T_e={:g} [K]) peak at {:g} [Hz] is outside the radiation field "
          "frequency range [{:g}, {:g}] [Hz]",
          mgi, nts, T_e_cell, nu_peak_planck, NU_MIN_R, NU_MAX_R);
    }
  }

  const auto nne = grid::get_nne(nonemptymgi);
  const auto propcell_width = grid::propcell_width_tmin(
      mgi, 0);  // pass mgi here because cellindex = mgi for direct map 1D or 2D, and doesn't matter for 3D grid
  const double compton_optical_depth_across_cell = SIGMA_T * nne * propcell_width * tratmid;

  if constexpr (RPKT_GREY_TYPE == RpktGreyType::JUST2022_TEMP_LANTHANIDEFRAC) {
    grid::kappagrey_allcells[nonemptymgi] = grid::calculate_cell_kappagrey(nonemptymgi);
  }
  const double radial_pos = grid::get_modelcell_mean_radial_pos_tmin(mgi) * tratmid;
  const double grey_optical_depth_across_cell =
      grid::kappagrey_allcells[nonemptymgi] * grid::get_rho(nonemptymgi) * propcell_width * tratmid;
  // cube corners will have radial pos > rmax, so clamp to 0.
  const double dist_to_outer_boundary = std::max(0., (globals::rmax * tratmid) - radial_pos);
  const auto grey_optical_depth =
      static_cast<float>(grid::kappagrey_allcells[nonemptymgi] * grid::get_rho(nonemptymgi) * dist_to_outer_boundary);
  printlnlog("modelgridindex {}, compton optical depth (/propgridcell) {:g}, grey optical depth (/propgridcell) {:g}",
             mgi, compton_optical_depth_across_cell, grey_optical_depth_across_cell);
  printlnlog("radial_pos {:g}, dist_to_outer_boundary {:g}, tau_dist {:g}", radial_pos, dist_to_outer_boundary,
             grey_optical_depth);

  grid::grey_depth_allcells[nonemptymgi] = grey_optical_depth;

  if ((grey_optical_depth >= globals::optical_depth_is_thick) && (nts < globals::num_grey_timesteps)) {
    printlnlog("timestep {} cell {} is treated in grey approximation (chi_grey {:g} [cm2/g], tau {:g} >= {:g})", nts,
               mgi, grid::kappagrey_allcells[nonemptymgi], grey_optical_depth, globals::optical_depth_is_thick);
    grid::thick_allcells[nonemptymgi] = grid::CellThickness::THICK;
  } else if (VPKT_ON && (grey_optical_depth > vpkt::optical_depth_is_thick_vpkt)) {
    grid::thick_allcells[nonemptymgi] = grid::CellThickness::THICK_VPKT_ONLY;
  } else {
    grid::thick_allcells[nonemptymgi] = grid::CellThickness::THIN;
  }

  if (grid::thick_allcells[nonemptymgi] == grid::CellThickness::THICK) {
    // a cell that became thick in this update has no thermal balance for its k-packets
    kpkt::reset_radiative_energy_factor(nonemptymgi);
    // cooling rates calculation can be skipped for thick cells
    // flag with negative numbers to indicate that the rates are invalid
    const auto ioncooling_contribs = kpkt::get_cell_ion_cooling_contribs(nonemptymgi);
    std::ranges::fill(ioncooling_contribs, -1.);
  } else if (globals::simulation_continued_from_saved && nts == globals::timestep_initial &&
             kpkt::get_cell_ion_cooling_contribs(nonemptymgi)[0] >= 0.) {
    // the gridsave file holds valid cooling rates for this timestep
    assert_always(kpkt::get_cell_ion_cooling_contribs(nonemptymgi).back() >= 0.);
  } else if (!cooling_rates_match_populations) {
    // the populations changed after the last T_e finder call, or the cell had no T_e solve
    // Cooling rates depend only on cell properties, precalculate total cooling
    // and ion contributions inside update grid and communicate between MPI tasks
    const auto sys_time_start_calc_kpkt_rates = std::chrono::steady_clock::now();

    printlog("calculating cooling_rates for timestep {} cell {}...", nts, mgi);

    // don't pass pointer to heatingcoolingrates because current populations and rates weren't used to determine T_e
    kpkt::calculate_cooling_rates(nonemptymgi, nullptr);

    const auto calc_kpkt_rates_duration =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_calc_kpkt_rates).count();
    printlnlog("took {:.1f} seconds", calc_kpkt_rates_duration);
  }

  if constexpr (expopac_bins_on) {
    if (grid::thick_allcells[nonemptymgi] != grid::CellThickness::THICK) {
      calculate_expansion_opacities(nonemptymgi);
    }
  }

  const auto update_grid_cell_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_update_cell).count();
  if (update_grid_cell_seconds > 1.) {
    printlnlog("update_grid_cell for cell {} timestep {} took {:.1f} seconds", mgi, nts, update_grid_cell_seconds);
  }
}

}  // anonymous namespace

//  update the matter quantities in the grid cells at the start of the new timestep.
void update_grid(JobFolderOutputFile& estimators_file, const int nts, const int nts_prev,
                 const std::chrono::steady_clock::time_point real_time_start) {
  const auto my_rank = globals::my_rank;
  const auto sys_time_start_update_grid = std::chrono::steady_clock::now();
  const auto startup_elapsed_seconds =
      std::chrono::duration<double>(sys_time_start_update_grid - real_time_start).count();
  const auto tmid = globals::timesteps[nts].mid;
  printlnlog("timestep {}: time before update grid (tstart + {:.1f} seconds) simtime ts_mid {:g} [days]", nts,
             startup_elapsed_seconds, tmid / DAY);

  globals::lte_iteration = (nts < globals::num_lte_timesteps);
  printlnlog("lte_iteration {}", globals::lte_iteration ? 1 : 0);
  assert_always(globals::num_lte_timesteps > 0);  // The first timestep must solve the ionisation balance in LTE

  if (NT_SCHEME == NonThermalScheme::NT_SPENCERFANO && (nts < globals::num_lte_timesteps + 1)) {
    printlnlog("timestep {}: skipping Spencer-Fano solutions for all cells (solver starts at timestep {})", nts,
               globals::num_lte_timesteps + 1);
  }

  const double tratmid = tmid / globals::tmin;

  // These values will not be used if nts == 0, but set them anyway
  // nts_prev is the previous timestep, unless this is timestep zero
  const double deltat = globals::timesteps[nts_prev].width;

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    radfield::normalise_bf_estimators(nts, nts_prev, deltat);
  }

  const auto ndo_nonempty = grid::get_ndo_nonempty(my_rank);
  heatingcoolingrates_thisrankcells.resize(ndo_nonempty);
  std::ranges::fill(heatingcoolingrates_thisrankcells, HeatingCoolingRates{});

  const auto nstart_nonempty = grid::get_nstart_nonempty(my_rank);

  if constexpr (NLTE_TIME_DEPENDENT_FIRST_TIMESTEP.has_value()) {
    // keep the state of the last grid update for the time terms, before the abundances and the
    // densities change for this timestep
    for (int nonemptymgi = nstart_nonempty; nonemptymgi < (nstart_nonempty + ndo_nonempty); nonemptymgi++) {
      nltepop_store_previous_state(nonemptymgi);
    }
  }

  // The total electron density needs the new abundances and the new mass density. The deposition rate densities need
  // the new mass density. Without USE_COMOVING_DENSITY_AND_PROPER_TIME, all cells have the same proper time, so they
  // use one set of decay coefficients.
  auto nuc_massfrac_coeffs = decay::calc_nuc_massfrac_coeffs(tmid, 1.);
  auto emission_power_per_mass = decay::calc_ana_emission_power_per_mass(nuc_massfrac_coeffs);
#ifdef _OPENMP
#pragma omp parallel for firstprivate(nuc_massfrac_coeffs, emission_power_per_mass)
#endif
  for (int nonemptymgi = nstart_nonempty; nonemptymgi < (nstart_nonempty + ndo_nonempty); nonemptymgi++) {
    if constexpr (USE_COMOVING_DENSITY_AND_PROPER_TIME) {
      nuc_massfrac_coeffs = decay::calc_nuc_massfrac_coeffs(tmid, grid::get_lorentz_factor(nonemptymgi));
      emission_power_per_mass = decay::calc_ana_emission_power_per_mass(nuc_massfrac_coeffs);
    }
    decay::update_abundances(nonemptymgi, nuc_massfrac_coeffs);

    const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
    const auto rho =
        static_cast<float>(grid::get_rho_tmin(mgi) / pow3(tratmid) / grid::get_lorentz_factor(nonemptymgi));
    // nne and the ground level populations are number densities of the last grid update, so they follow the expansion
    // to the new density. The other NLTE level populations are per unit of mass density. The first grid update of a
    // job has no previous density.
    if (const float rho_prev = grid::get_rho(nonemptymgi); rho_prev > 0.) {
      const float density_ratio = rho / rho_prev;
      grid::set_nne(nonemptymgi, grid::get_nne(nonemptymgi) * density_ratio);
      for (auto& groundlevelpop : grid::ion_groundlevelpops_allcells.subspan(
               static_cast<ptrdiff_t>(nonemptymgi) * get_includedions(), get_includedions())) {
        groundlevelpop *= density_ratio;
      }
    }
    grid::set_rho(nonemptymgi, rho);
    grid::set_nnetot(nonemptymgi);
    nonthermal::calculate_deposition_rate_density(
        nonemptymgi, heatingcoolingrates_thisrankcells.at(nonemptymgi - nstart_nonempty), emission_power_per_mass);
  }

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (int nonemptymgi = nstart_nonempty; nonemptymgi < (nstart_nonempty + ndo_nonempty); nonemptymgi++) {
    update_grid_cell(nonemptymgi, nts, nts_prev, tratmid, deltat,
                     heatingcoolingrates_thisrankcells.at(nonemptymgi - nstart_nonempty));
  }

  // serial output of estimator data to this ranks estimator file cell by cell
  const auto nstart = grid::get_nstart(my_rank);
  const auto ndo = grid::get_ndo(my_rank);
  if (ndo > 0) {
    printlnlog("writing to estimators file timestep {} mgi {} to {} (inclusive)", nts, nstart, nstart + ndo - 1);
    for (int mgi = nstart; mgi < (nstart + ndo); mgi++) {
      const auto nonemptymgi = (grid::get_numpropcells(mgi) > 0) ? grid::get_nonemptymgi_of_mgi(mgi) : -1;
      if (nonemptymgi >= 0) {
        assert_always(nonemptymgi >= nstart_nonempty);
        assert_always(nonemptymgi < (nstart_nonempty + ndo_nonempty));
        if constexpr (USE_COMOVING_DENSITY_AND_PROPER_TIME) {
          nuc_massfrac_coeffs = decay::calc_nuc_massfrac_coeffs(tmid, grid::get_lorentz_factor(nonemptymgi));
        }
        write_to_estimators_file(estimators_file.stream(), nonemptymgi, nts,
                                 heatingcoolingrates_thisrankcells.at(nonemptymgi - nstart_nonempty),
                                 nuc_massfrac_coeffs);
      } else {
        // modelgrid cells that are not represented in the simulation grid
        std::println(estimators_file.stream(), "timestep {} modelgridindex {} EMPTYCELL", nts, mgi);
      }

      std::println(estimators_file.stream());
    }
  }

  globals::max_path_step = std::min(1.e35, globals::vmax * tmid / 10.);
  printlnlog("max_path_step {:g}", globals::max_path_step);

  const auto time_update_grid_end_thisrank = std::chrono::steady_clock::now();
  const auto rank_process_time =
      std::chrono::duration<double>(time_update_grid_end_thisrank - sys_time_start_update_grid).count();
  printlnlog("timestep {}: finished update grid for rank {} (took {:.1f} seconds)", nts, my_rank, rank_process_time);

  // Without WRITE_COMBINED_ALLRANK_OUT_FILES, this write before the barrier puts the timestep into the file of each
  // rank, also when another rank stops in its grid update.
  estimators_file.write_timestep_text();
  nltepop_write_timestep_text();
  radfield::write_timestep_text();
  if constexpr (WRITE_COMBINED_ALLRANK_OUT_FILES) {
    // the other ranks return after their own send, before rank 0 writes the combined files
    printlnlog("timestep {}: time after {} (took {:.1f} seconds)", nts,
               my_rank == 0 ? "rank 0 wrote the combined files" : "this rank sent its text to rank 0",
               std::chrono::duration<double>(std::chrono::steady_clock::now() - time_update_grid_end_thisrank).count());
  }

  MPI_Barrier_allranks();
  const auto time_update_grid_end_allranks = std::chrono::steady_clock::now();
  const auto rank_wait_time =
      std::chrono::duration<double>(time_update_grid_end_allranks - time_update_grid_end_thisrank).count();
  const auto rank_total_time =
      std::chrono::duration<double>(time_update_grid_end_allranks - sys_time_start_update_grid).count();
  printlnlog(
      "timestep {}: time after update grid on all processes (rank {} took {:.1f}s, waited {:.1f}s, total {:.1f}s)", nts,
      my_rank, rank_process_time, rank_wait_time, rank_total_time);
}
