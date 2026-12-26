// The radiation field model: accumulates Monte Carlo estimators of the radiation field
// (full-spectrum and binned J_nu, plus detailed bound-bound Jb_lu estimators) and fits diluted
// blackbodies (W, T_R) per cell and per frequency bin for use in the photoionisation and heating rates.
//
// Shingles et al. (2020), MNRAS, 492, 2029-2043, section 2.2, doi:10.1093/mnras/stz3412, describe the multibin
// radiation field model and the photoionisation, bound-bound, and heating estimators.

#include "radfield.h"

#include <algorithm>
#include <array>
#include <bit>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <format>
#include <initializer_list>
#include <iterator>
#include <optional>
#include <print>
#include <span>
#include <utility>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>

#include <cstdint>

#include "toms748.h"
#pragma clang unsafe_buffer_usage end

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "globals.h"
#include "grid.h"
#include "mpi_logging.h"
#include "outputfilestream.h"
#include "rpkt.h"
#include "sn3d.h"

namespace radfield {

namespace {

constexpr double bins_T_R_min = 500;
constexpr double bins_T_R_max = 250000;

static_assert(RADFIELDBINCOUNT > 1, "RADFIELDBINCOUNT must be at least 2, because the last bin is the T_e superbin");

static_assert(RADFIELDBINS_T_E_SUPERBIN_NU_MAX > RADFIELDBINS_NU_MAX,
              "RADFIELDBINS_T_E_SUPERBIN_NU_MAX must exceed RADFIELDBINS_NU_MAX.");

static_assert(!DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP has a value");
#if defined REPRODUCIBLE && REPRODUCIBLE
static_assert(!DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() || !DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS,
              "DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS must be false in a build with REPRODUCIBLE=ON when "
              "DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP has a value");
#endif
static_assert(!DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() || !DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS ||
                  cellcache_singleslot,
              "DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS must be false when cellcache_singleslot is false and "
              "DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP has a value. A build with GPU=ON sets cellcache_singleslot to "
              "false");

// the photoionisation tables assume a Planck radiation field, so they cannot use the fits of the bins
static_assert(!MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value() || !USE_LUT_PHOTOION,
              "USE_LUT_PHOTOION must be false when MULTIBIN_RADFIELD_FIRST_TIMESTEP has a value");

std::vector<double> J_normfactor;

struct RadFieldBins {
  std::vector<double> J_raw;
  std::vector<double> nuJ_raw;

  void resize(const ptrdiff_t nonempty_npts_model) {
    reserve_resize(J_raw, nonempty_npts_model * RADFIELDBINCOUNT);
    reserve_resize(nuJ_raw, nonempty_npts_model * RADFIELDBINCOUNT);
  }
};

constexpr double radfieldbins_delta_nu =
    (RADFIELDBINS_NU_MAX - RADFIELDBINS_NU_MIN) / (RADFIELDBINCOUNT - 1);  // - 1 for the top super bin

RadFieldBins radfieldbins;

MPI_shared_array<float> radfieldbin_solutions_W;

MPI_shared_array<float> radfieldbin_solutions_T_R;

struct Jb_lu_estimator {
  double value = 0.;
  int contribcount = 0;
};

int detailed_linecount = 0;

// the lineindex of each line with a detailed Jb_lu estimator
std::vector<int> detailed_lineindices;

std::vector<std::vector<Jb_lu_estimator>> prev_Jb_lu_normed{};  // value from the previous timestep
std::vector<std::vector<Jb_lu_estimator>> Jb_lu_raw{};  // unnormalised estimator for the current timestep

MPI_shared_array<float> prev_bfrate_normed{};  // values from the previous timestep
// unnormalised estimators for the current timestep, in the node-shared array or in the array of this rank
MPI_shared_array<double> bfrate_raw_node_shared{};
std::vector<double> bfrate_raw_this_rank;
std::span<double> bfrate_raw;
// with node-shared accumulators, the unnormalised estimators that this rank adds for the cell of a packet group
std::vector<double> bfrate_raw_packet_group;

// for the detailed bf estimators: maps an index into the allphixstargets arrays (the
// element/ion/level/phixstargetindex ordering) to the same continuum's index in the nu_edge-sorted
// globals::allcont arrays. Built in init() as the inverse of the sort permutation from setup_phixs_list().
MPI_shared_array<int> allcontindex_of_allphixstargetindex{};

// J and nuJ are accumulated and then normalised in-place
// i.e. be sure the normalisation has been applied (exactly once) before using the values here!

std::vector<double> J;  // after normalisation: [erg/s/sr/cm2]

std::vector<double> nuJ;  // after normalisation: [erg/s/sr/cm2 Hz]

JobFolderOutputFile radfieldfile;
PaddedMutex radfieldfile_mutex;

constexpr auto get_bin_nu_upper(const int binindex) -> double {
  assert_testmodeonly(binindex >= 0);
  assert_testmodeonly(binindex < RADFIELDBINCOUNT);
  if (binindex == RADFIELDBINCOUNT - 1) {
    return RADFIELDBINS_T_E_SUPERBIN_NU_MAX;
  }
  // The sum of the bin widths can differ from the lower edge of the superbin by one rounding unit.
  if (binindex == RADFIELDBINCOUNT - 2) {
    return RADFIELDBINS_NU_MAX;
  }
  return RADFIELDBINS_NU_MIN + ((binindex + 1) * radfieldbins_delta_nu);
}

constexpr auto get_bin_nu_lower(const int binindex) -> double {
  assert_testmodeonly(binindex >= 0);
  assert_testmodeonly(binindex < RADFIELDBINCOUNT);

  if (binindex > 0) {
    return get_bin_nu_upper(binindex - 1);
  }
  return RADFIELDBINS_NU_MIN;
}

// find the left-closed bin [nu_lower, nu_upper) that nu belongs to
constexpr auto select_bin(const double nu) -> int {
  if (nu < RADFIELDBINS_NU_MIN) {
    return -2;  // out of range, nu lower than lowest bin's lower boundary
  }
  if (nu >= RADFIELDBINS_T_E_SUPERBIN_NU_MAX) {
    // out of range, nu higher than highest bin's upper boundary
    return -1;
  }
  if (nu >= RADFIELDBINS_NU_MAX) {
    // in the superbin. separate case because the delta_nu is different to the other bins
    return RADFIELDBINCOUNT - 1;
  }

  const auto binindex = static_cast<int>(get_linearbinindex(nu, RADFIELDBINS_NU_MIN, radfieldbins_delta_nu));

  // Near an edge, the quotient can round to the adjacent bin in either direction.
  if (nu < get_bin_nu_lower(binindex)) {
    return binindex - 1;
  }
  if (nu >= get_bin_nu_upper(binindex)) {
    return binindex + 1;
  }
  assert_testmodeonly(binindex >= 0);
  assert_testmodeonly(binindex < (RADFIELDBINCOUNT - 1));  // -1 because the superbin is a special case

  return binindex;
}

static_assert(get_bin_nu_lower(1) == get_bin_nu_upper(0));  // bins are contiguous
static_assert(select_bin(RADFIELDBINS_NU_MIN / 2) == -2);  // below the lowest bin
static_assert(select_bin(RADFIELDBINS_NU_MIN) == 0);  // bins are left-closed
static_assert(select_bin(RADFIELDBINS_NU_MAX) == RADFIELDBINCOUNT - 1);  // start of the T_e superbin
static_assert(select_bin(RADFIELDBINS_T_E_SUPERBIN_NU_MAX) == -1);  // at and above the superbin upper bound
static_assert([] {
  for (int binindex = 1; binindex < RADFIELDBINCOUNT; binindex++) {
    const double edge = get_bin_nu_lower(binindex);
    // std::nextafter is not constexpr on all compilers. Each edge has a positive frequency.
    const auto edge_bits = std::bit_cast<std::uint64_t>(edge);
    if (select_bin(std::bit_cast<double>(edge_bits - 1)) != binindex - 1 || select_bin(edge) != binindex ||
        select_bin(std::bit_cast<double>(edge_bits + 1)) != binindex) {
      return false;
    }
  }
  return true;
}());

// associate a Jb_lu estimator with a particular lineindex to be used instead of the general radiation field model
void add_detailed_line(const int lineindex) {
  detailed_linecount++;
  for (int nonemptymgi = 0; nonemptymgi < grid::get_nonempty_npts_model(); nonemptymgi++) {
    prev_Jb_lu_normed[nonemptymgi].push_back({.value = 0, .contribcount = -1});
    assert_always(detailed_linecount == std::ssize(prev_Jb_lu_normed[nonemptymgi]));

    // zero_estimators() only clears the entries, so the slot must exist first
    Jb_lu_raw[nonemptymgi].push_back({.value = 0, .contribcount = 0});
    assert_always(detailed_linecount == std::ssize(Jb_lu_raw[nonemptymgi]));
  }
  detailed_lineindices.push_back(lineindex);
  assert_always(detailed_linecount == std::ssize(detailed_lineindices));
}

// get the normalised J value for a bin
auto get_bin_J(const std::ptrdiff_t nonemptymgi, const int binindex) -> double {
  assert_testmodeonly(J_normfactor[nonemptymgi] > 0.0);
  assert_testmodeonly(binindex >= 0);
  assert_testmodeonly(binindex < RADFIELDBINCOUNT);
  return radfieldbins.J_raw[(nonemptymgi * RADFIELDBINCOUNT) + binindex] * J_normfactor[nonemptymgi];
}

// get the normalised nuJ value for a bin
auto get_bin_nuJ(const std::ptrdiff_t nonemptymgi, const int binindex) -> double {
  assert_testmodeonly(J_normfactor[nonemptymgi] > 0.0);
  assert_testmodeonly(binindex >= 0);
  assert_testmodeonly(binindex < RADFIELDBINCOUNT);
  return radfieldbins.nuJ_raw[(nonemptymgi * RADFIELDBINCOUNT) + binindex] * J_normfactor[nonemptymgi];
}

// get <nuJ> / <J> for a bin
auto get_bin_nu_bar(const std::ptrdiff_t nonemptymgi, const int binindex) -> double {
  const double nuJ_bin = get_bin_nuJ(nonemptymgi, binindex);
  const double J_bin = get_bin_J(nonemptymgi, binindex);
  return nuJ_bin / J_bin;
}

auto get_bin_W(const std::ptrdiff_t nonemptymgi, const int binindex) -> float {
  return radfieldbin_solutions_W[(nonemptymgi * RADFIELDBINCOUNT) + binindex];
}

auto get_bin_T_R(const std::ptrdiff_t nonemptymgi, const int binindex) -> float {
  return radfieldbin_solutions_T_R[(nonemptymgi * RADFIELDBINCOUNT) + binindex];
}

void update_bfestimators(const ptrdiff_t nonemptymgi, const double distance_e_cmf, const double nu_cmf,
                         const Phixslist& phixslist) {
  assert_testmodeonly(DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value());

  // The photoionisation rate coefficient is a comoving-frame path-length estimator, the same as J. In rpkt.cc,
  // update_estimators() applies the Doppler factor of RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH to distance_e_cmf.
  const double distance_e_cmf_over_nu = distance_e_cmf / nu_cmf;

  // The packet has propagated since the phixslist was built, so nu_cmf has drifted (downwards) from the value the
  // list was truncated at. Re-deriving the bounds from the current nu_cmf can therefore narrow the range further
  // than the stored phixslist.bfestimbegin/bfestimend, and the contributions are only made over that narrower range.
  const auto bfestimcount = std::ssize(globals::bfestim_nu_edge);

  assert_testmodeonly(phixslist.bfestimend <= bfestimcount);
  const auto bfestimend =
      std::ranges::distance(globals::bfestim_nu_edge.begin(),
                            std::ranges::upper_bound(globals::bfestim_nu_edge.first(phixslist.bfestimend), nu_cmf));
  assert_testmodeonly(bfestimend <= bfestimcount);
  assert_testmodeonly(phixslist.bfestimbegin >= 0);
  // bfestimend was recalculated from the current (lower) nu_cmf, so it can fall below the bfestimbegin that
  // was stored for the higher nu_cmf. Clamp so that the subspan count below can never go negative (which
  // would wrap to a huge size_t), which just leaves an empty range with no contributions to make.
  const auto bfestimbegin_stored = std::min<ptrdiff_t>(phixslist.bfestimbegin, bfestimend);
  const auto bfestimbegin = std::ranges::distance(
      globals::bfestim_nu_edge.begin(),
      std::ranges::lower_bound(globals::bfestim_nu_edge.subspan(bfestimbegin_stored, bfestimend - bfestimbegin_stored),
                               nu_cmf / last_phixs_nuovernuedge));

  // with node-shared accumulators, the cell cache slot of this rank holds the cell of the packet group
  assert_testmodeonly(!DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS ||
                      get_cellcache(static_cast<int>(nonemptymgi)).nonemptymgi == nonemptymgi);
  const auto bfrate_raw_cell = DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS
                                   ? std::span{bfrate_raw_packet_group}
                                   : bfrate_raw.subspan(nonemptymgi * bfestimcount, bfestimcount);
  for (auto bfestimindex = bfestimbegin; bfestimindex < bfestimend; bfestimindex++) {
    atomicadd(bfrate_raw_cell[bfestimindex], phixslist.gamma_contr[bfestimindex] * distance_e_cmf_over_nu);
  }
}

// Series expansion used for computing the integral of the Planck function between x and infinity,
// where x = H * nu / (KB * T_R). epsrel is the relative error for convergence of the sum, i.e. the termination
// condition is term < sum * epsrel.
auto partial_planck_integral_x_to_inf(const double x, const double epsrel) -> double {
  assert_testmodeonly(x >= 0);
  if (x > 700) {
    return 0.0;  // e^-x underflows double precision anyway
  }

  double sum = 0.0;
  for (int n = 1; n < 1000; ++n) {
    const double n2 = n * n;
    const double n3 = n2 * n;
    const double n4 = n3 * n;

    const double term = std::exp(-n * x) * ((pow3(x) / n) + (3.0 * pow2(x) / n2) + (6.0 * x / n3) + (6.0 / n4));
    sum += term;

    if (term < sum * epsrel) {
      break;  // Convergence check
    }
  }
  return sum;
}

// Similar to partial_planck_integral_x_to_inf except with an extra factor of nu in the integrand
auto partial_nu_planck_integral_x_to_inf(const double x, const double epsrel) -> double {
  assert_testmodeonly(x >= 0);
  if (x > 700) {
    return 0.0;  // e^-x underflows double precision
  }

  double sum = 0.0;
  for (int n = 1; n < 1000; ++n) {
    const double n2 = n * n;
    const double n3 = n2 * n;
    const double n4 = n3 * n;
    const double n5 = n4 * n;

    const double term = std::exp(-n * x) *
                        ((pow4(x) / n) + (4.0 * pow3(x) / n2) + (12.0 * pow2(x) / n3) + (24.0 * x / n4) + (24.0 / n5));
    sum += term;

    if (term < sum * epsrel) {
      break;
    }
  }
  return sum;
}

constexpr double x_max_power_series = 0.1;

// The integral from 0 to x of t^3 / expm1(t), or of t^4 / expm1(t) with times_nu, for 0 <= x <= x_max_power_series.
// The power series t / expm1(t) = 1 - t/2 + t^2/12 - t^4/720 + ... then has a relative error below 4e-11.
auto partial_planck_integral_zero_to_x(const double x, const bool times_nu) -> double {
  assert_testmodeonly(x >= 0 && x <= x_max_power_series);
  return times_nu ? pow4(x) * ((1. / 4.) - (x / 10.) + (pow2(x) / 72.) - (pow4(x) / 5760.))
                  : pow3(x) * ((1. / 3.) - (x / 8.) + (pow2(x) / 60.) - (pow4(x) / 5040.));
}

constexpr double max_x_width_narrow_bin = 2.;

// The integral from x_low to x_high of x^3 / expm1(x), or of x^4 / expm1(x) with times_nu, with the 8-point
// Gauss-Legendre rule. The nearest poles of the integrand are at x = +-2 pi i, so for x_high - x_low <=
// max_x_width_narrow_bin the error of the rule is smaller than the rounding error. The series expansion of a narrow bin
// is a difference of two almost equal sums, and this rule has no such cancellation.
auto partial_planck_integral_narrow_bin(const double x_low, const double x_high, const bool times_nu) -> double {
  assert_testmodeonly(x_low >= 0 && x_high > x_low && x_high - x_low <= max_x_width_narrow_bin);
  // the positive roots of the Legendre polynomial P_8 on [-1, 1], and their weights
  constexpr auto gauss_legendre_nodes =
      std::to_array({0.18343464249564981, 0.52553240991632899, 0.79666647741362673, 0.96028985649753629});
  constexpr auto gauss_legendre_weights =
      std::to_array({0.36268378337836199, 0.31370664587788727, 0.22238103445337448, 0.10122853629037626});
  const double x_mid = 0.5 * (x_low + x_high);
  const double x_half_width = 0.5 * (x_high - x_low);
  double sum = 0.;
  for (size_t i = 0; i < gauss_legendre_nodes.size(); i++) {
    for (const double x :
         {x_mid - (x_half_width * gauss_legendre_nodes[i]), x_mid + (x_half_width * gauss_legendre_nodes[i])}) {
      sum += gauss_legendre_weights[i] * (times_nu ? pow4(x) : pow3(x)) / std::expm1(x);
    }
  }
  return x_half_width * sum;
}

// Calculate the intensity-weighted mean frequency without allowing the common Wien-tail exponential to underflow.
auto calculate_planck_mean_frequency(const double temperature, const double nu_low, const double nu_high) -> double {
  assert_testmodeonly(temperature > 0.);
  assert_testmodeonly(nu_low >= 0.);
  assert_testmodeonly(nu_high > nu_low);

  const double x_low = (H * nu_low) / (KB * temperature);
  const double x_high = (H * nu_high) / (KB * temperature);

  // For x >= 100, replacing 1 / (exp(x) - 1) with exp(-x) has a relative error below 4e-44 (and an absolute error
  // proportional to exp(-2x)). Factoring exp(-x_low) out of both moments prevents the individual Planck integrals
  // from underflowing. Using expm1 also keeps the difference between the two incomplete-gamma polynomials accurate
  // for narrow bins.
  constexpr double wien_tail_threshold = 100.;
  if (x_low >= wien_tail_threshold) {
    const auto moment3_tail_polynomial = [](const double x) { return pow3(x) + (3 * pow2(x)) + (6 * x) + 6; };
    const auto moment4_tail_polynomial = [](const double x) {
      return pow4(x) + (4 * pow3(x)) + (12 * pow2(x)) + (24 * x) + 24;
    };
    const auto scaled_bin_moment = [x_low, x_high](const auto tail_polynomial) {
      const double bin_width = x_high - x_low;
      const double exp_minus_bin_width = std::exp(-bin_width);
      const double polynomial_low = tail_polynomial(x_low);
      const double polynomial_high = tail_polynomial(x_high);
      return (-std::expm1(-bin_width) * polynomial_low) - (exp_minus_bin_width * (polynomial_high - polynomial_low));
    };

    const double planck_moment = scaled_bin_moment(moment3_tail_polynomial);
    const double nu_planck_moment = scaled_bin_moment(moment4_tail_polynomial);
    assert_testmodeonly(planck_moment > 0.);
    assert_testmodeonly(nu_planck_moment > 0.);

    return (KB * temperature / H) * (nu_planck_moment / planck_moment);
  }

  const double nu_planck_integral = calculate_planck_integral(temperature, nu_low, nu_high, true);
  const double planck_integral = calculate_planck_integral(temperature, nu_low, nu_high, false);
  return nu_planck_integral / planck_integral;
}

// nu_bar_planck_minus_estimator = nu_bar_planck(T_R) - nu_bar_estimator, where nu_bar is the intensity-weighted mean
// frequency in a bin, which is given by the ratio of nuJ and J estimators.
auto nu_bar_planck_minus_estimator(const double T_R, const int nonemptymgi, const int binindex) -> double {
  const double nu_lower = get_bin_nu_lower(binindex);
  const double nu_upper = get_bin_nu_upper(binindex);
  const double nu_bar_estimator = get_bin_nu_bar(nonemptymgi, binindex);

  const double nu_bar_planck_T_R = calculate_planck_mean_frequency(T_R, nu_lower, nu_upper);

  const double delta_nu_bar = nu_bar_planck_T_R - nu_bar_estimator;

  if (!std::isfinite(delta_nu_bar)) {
    printlnlog(
        "[warning] nu_bar_planck_minus_estimator: cell {} bin {}: delta_nu_bar is {:g}. T_R {:g} [K] nu_lower {:g} "
        "[Hz] nu_upper {:g} [Hz] nu_bar_planck_T_R {:g} [Hz] nu_bar_estimator {:g} [Hz]",
        grid::get_mgi_of_nonemptymgi(nonemptymgi), binindex, delta_nu_bar, T_R, nu_lower, nu_upper, nu_bar_planck_T_R,
        nu_bar_estimator);
  }

  return delta_nu_bar;
}

// Find the radiation temperature of a bin by matching the Planck mean frequency to the bin's nuJ/J estimator.
// nu_bar_planck_minus_estimator() increases with T_R, so a root outside [bins_T_R_min, bins_T_R_max] is clamped to
// whichever bound it lies beyond.
auto find_bin_T_R(const int nonemptymgi, const int binindex) -> float {
  const auto f_deltanubar = [nonemptymgi, binindex](const double T_R) {
    return nu_bar_planck_minus_estimator(T_R, nonemptymgi, binindex);
  };

  const double f_Tmin = f_deltanubar(bins_T_R_min);
  const double f_Tmax = f_deltanubar(bins_T_R_max);

  if (!std::isfinite(f_Tmin) || !std::isfinite(f_Tmax) || f_Tmax == 0.) {
    return bins_T_R_max;
  }
  if (f_Tmin == 0.) {
    return bins_T_R_min;
  }

  // a sign change over the interval guarantees a root that the bracketing solver can find
  if (f_Tmin * f_Tmax < 0) {
    constexpr double epsrel = 1e-4;
    const auto maxit = 100U;

    uintmax_t iteration_num = maxit;
    const auto result =
        toms748_solve(f_deltanubar, bins_T_R_min, bins_T_R_max, f_Tmin, f_Tmax, ftol<epsrel>, iteration_num);
    const auto T_R_solution = static_cast<float>(0.5 * (result.first + result.second));
    if (iteration_num >= maxit) {
      printlnlog(
          "[warning] find_bin_T_R: cell {} bin {}: T_R did not converge within {} iterations. interval [{:g}, "
          "{:g}] [K]",
          grid::get_mgi_of_nonemptymgi(nonemptymgi), binindex, iteration_num, result.first, result.second);
    }
    return T_R_solution;
  }
  return static_cast<float>(f_Tmax < 0. ? bins_T_R_max : bins_T_R_min);
}

void set_params_fullspec(const int nonemptymgi, const int timestep) {
  const auto modelgridindex = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  // J = 0 is a cell with no radiation, so T_J is MINTEMP and the clamp reports it
  const auto T_J = get_T_J_from_J(nonemptymgi);
  grid::TJ_allcells[nonemptymgi] = T_J;

  if (J[nonemptymgi] <= 0.) {
    // no radiation in the cell
    printlnlog("[warning] cell {} has J = 0, so T_R = MINTEMP and W = 0", modelgridindex);
    grid::TR_allcells[nonemptymgi] = MINTEMP;
    grid::W_allcells[nonemptymgi] = 0.;
  } else {
    const double nubar = nuJ[nonemptymgi] / J[nonemptymgi];
    auto T_R = static_cast<float>(H * nubar / KB / 3.832229494);
    if (T_R > MAXTEMP) {
      printlnlog("[warning] temperature estimator T_R = {:g} exceeds T_max {:g} in cell {}. Setting T_R = T_max!", T_R,
                 MAXTEMP, modelgridindex);
      T_R = MAXTEMP;
    } else if (T_R < MINTEMP) {
      printlnlog("[warning] temperature estimator T_R = {:g} below T_min {:g} in cell {}. Setting T_R = T_min!", T_R,
                 MINTEMP, modelgridindex);
      T_R = MINTEMP;
    }
    grid::TR_allcells[nonemptymgi] = T_R;

    const auto W = static_cast<float>(J[nonemptymgi] * PI / STEBO / pow4(T_R));
    grid::W_allcells[nonemptymgi] = W;

    printlnlog(
        "Full-spectrum fit radfield for cell {} at timestep {}: J {:g}, lambda_bar {:5.1f} [Angstrom], T_J {:g} [K], "
        "T_R {:g} [K], W {:g}",
        modelgridindex, timestep, J[nonemptymgi], 1e8 * CLIGHT / nubar, T_J, T_R, W);
  }
}

auto get_allcontindex(const int element, const int lowerion, const int lower, const int phixstargetindex) -> int {
  // direct lookup via the precomputed inverse of the nu_edge sort permutation (built in init())
  if (allcontindex_of_allphixstargetindex.empty()) {
    // there are no continua (or init() has not been called), so nothing can be found
    return -1;
  }
  const auto allphixstargetindex =
      get_allphixstargetindex(get_uniquelevelindex(element, lowerion, lower), phixstargetindex);
  assert_testmodeonly(allphixstargetindex >= 0);
  assert_testmodeonly(allphixstargetindex < allcontindex_of_allphixstargetindex.ssize());
  return allcontindex_of_allphixstargetindex[allphixstargetindex];
}

void write_to_file(const int nonemptymgi, const int timestep) {
  assert_always(MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value());
  const int modelgridindex = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  [[maybe_unused]] const ScopedMutex lock{radfieldfile_mutex};

  for (int binindex = -1 - detailed_linecount; binindex < RADFIELDBINCOUNT; binindex++) {
    double nu_lower = 0.;
    double nu_upper = 0.;
    double nuJ_out = 0.;
    double J_out = 0.;
    float T_R = 0.;
    float W = 0.;
    double J_nu_bar = 0.;

    if (binindex >= 0) {
      nu_lower = get_bin_nu_lower(binindex);
      nu_upper = get_bin_nu_upper(binindex);
      nuJ_out = get_bin_nuJ(nonemptymgi, binindex);
      J_out = get_bin_J(nonemptymgi, binindex);
      T_R = get_bin_T_R(nonemptymgi, binindex);
      W = get_bin_W(nonemptymgi, binindex);
      J_nu_bar = J_out / (nu_upper - nu_lower);
    } else if (binindex == -1) {  // bin -1 is the full spectrum fit
      nuJ_out = nuJ[nonemptymgi];
      J_out = J[nonemptymgi];
      T_R = grid::TR_allcells[nonemptymgi];
      W = grid::W_allcells[nonemptymgi];
    } else {  // use binindex < -1 for detailed line Jb_lu estimators
      const int jblueindex = -2 - binindex;  // -2 is the first detailed line, -3 is the second, etc
      const int lineindex = detailed_lineindices[jblueindex];
      const double nu_trans = globals::linelist.nu[lineindex];
      nu_lower = nu_trans;
      nu_upper = nu_trans;
      nuJ_out = -1.;
      J_out = -1.;
      T_R = -1.;
      W = -1.;
      J_nu_bar = prev_Jb_lu_normed[nonemptymgi][jblueindex].value;
    }

    std::println(radfieldfile.stream(), "{:d} {:d} {:d} {:.5e} {:.5e} {:.3e} {:.3e} {:.3e} {:.1f} {:.5e}", timestep,
                 modelgridindex, binindex, nu_lower, nu_upper, nuJ_out, J_out, J_nu_bar, T_R, W);
  }
}

}  // anonymous namespace

// Compute the integral of the Planck function (or nu times the Planck function) between frequency nu=nu_low to
// nu=nu_high. Units are ergs/s/sr/cm2 for the integral of the Planck function, and ergs/s2/sr/cm2 for the integral of
// nu times the Planck function.
auto calculate_planck_integral(const double temperature, const double nu_low, const double nu_high, const bool times_nu)
    -> double {
  if (temperature <= 0) {
    return 0.0;
  }

  constexpr double epsrel = 1e-15;  // relative error for convergence of the series expansion

  // integration variable x = H * nu / (KB * T_R)
  const double x_low = (H * nu_low) / (KB * temperature);
  const double x_high = (H * nu_high) / (KB * temperature);

  if (x_low > 700) {
    return 0.;  // e^-x underflows double precision
  }

  const double constant_factor = times_nu ? (2.0 * pow5(KB) * pow5(temperature)) / (pow4(H) * pow2(CLIGHT))
                                          : (2.0 * pow4(KB) * pow4(temperature)) / (pow3(H) * pow2(CLIGHT));

  if (x_high - x_low <= max_x_width_narrow_bin) {
    return constant_factor * partial_planck_integral_narrow_bin(x_low, x_high, times_nu);
  }

  const auto partial_integral_x_to_inf =
      times_nu ? partial_nu_planck_integral_x_to_inf : partial_planck_integral_x_to_inf;

  // below this x, the series expansion needs more than its maximum of 999 terms
  constexpr double x_low_min_series_expansion = 0.013;
  // a bin wider than max_x_width_narrow_bin has x_high > x_max_power_series
  static_assert(max_x_width_narrow_bin > x_max_power_series);
  if (x_low < x_low_min_series_expansion) {
    const double power_series_integral = partial_planck_integral_zero_to_x(x_max_power_series, times_nu) -
                                         partial_planck_integral_zero_to_x(x_low, times_nu);
    return constant_factor * (power_series_integral + (partial_integral_x_to_inf(x_max_power_series, epsrel) -
                                                       partial_integral_x_to_inf(x_high, epsrel)));
  }

  return constant_factor * (partial_integral_x_to_inf(x_low, epsrel) - partial_integral_x_to_inf(x_high, epsrel));
}

void init() {
  // this should be called only after the atomic data is in memory

  const ptrdiff_t nonempty_npts_model = grid::get_nonempty_npts_model();

  reserve_resize(J_normfactor, nonempty_npts_model);
  reserve_resize(J, nonempty_npts_model);
  reserve_resize(nuJ, nonempty_npts_model);

  reserve_resize(prev_Jb_lu_normed, nonempty_npts_model);
  reserve_resize(Jb_lu_raw, nonempty_npts_model);

  detailed_linecount = 0;

  if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
    for (int i = 0; i < globals::nlines; i++) {
      const int element = globals::linelist.elementindex[i];
      const int Z = get_atomicnumber(element);
      if (Z == 26) {
        const int ion = globals::linelist.ionindex[i];
        const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
        const auto lower_uniquelevelindex = globals::linelist.uniquelevelindex_lower[i];
        const int lowerlevel = lower_uniquelevelindex - ionuniquelevelindexstart;

        if (lowerlevel <= 15) {  // selection for detailed estimators (by lower-level index)
          add_detailed_line(i);
        }
      }
    }
    printlnlog("There are {} lines with detailed Jblue_lu estimators.", detailed_linecount);
  }

  printlog("DETAILED_BF_ESTIMATORS {}", DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() ? "ON" : "OFF");
  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    printlnlog(" from timestep {}{}", *DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP,
               DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS ? ", with the accumulators in node shared memory" : "");
  } else {
    printlnlog("");
  }

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    printlnlog("The multibin radiation field is being used from timestep {} onwards.",
               *MULTIBIN_RADFIELD_FIRST_TIMESTEP);

    printlnlog(
        "Initialising multibin radiation field with {} bins from ({:.2f} [eV], {:6.1f} [A]) to ({:.2f} [eV], "
        "{:6.1f} [A]) and a T_e superbin up to ({:.2f} [eV], {:6.1f} [A]).",
        RADFIELDBINCOUNT - 1, H * RADFIELDBINS_NU_MIN / EV, 1e8 * CLIGHT / RADFIELDBINS_NU_MIN,
        H * RADFIELDBINS_NU_MAX / EV, 1e8 * CLIGHT / RADFIELDBINS_NU_MAX, H * RADFIELDBINS_T_E_SUPERBIN_NU_MAX / EV,
        1e8 * CLIGHT / RADFIELDBINS_T_E_SUPERBIN_NU_MAX);
    radfieldfile.open("radfield", grid::get_ndo_nonempty(globals::my_rank) > 0,
                      "timestep modelgridindex bin_num nu_lower nu_upper nuJ J J_nu_avg T_R W\n");

    const size_t mem_usage_bins = nonempty_npts_model * RADFIELDBINCOUNT * 2 * sizeof(double);
    radfieldbins.resize(nonempty_npts_model);

    printlnlog("[info] mem_usage: radiation field bin accumulators for non-empty cells occupy {:.3f} MB",
               mem_usage_bins / 1024. / 1024.);

    radfieldbin_solutions_W = MPI_shared_array<float>(nonempty_npts_model * RADFIELDBINCOUNT);

    radfieldbin_solutions_T_R = MPI_shared_array<float>(nonempty_npts_model * RADFIELDBINCOUNT);

    const size_t mem_usage_bin_solutions = nonempty_npts_model * RADFIELDBINCOUNT * 2 * sizeof(float);
    printlnlog(
        "[info] mem_usage: radiation field bin solutions for non-empty cells occupy {:.3f} MB (node shared memory)",
        mem_usage_bin_solutions / 1024. / 1024.);
  } else {
    printlnlog("The radiation field model is a full-spectrum fit to a single dilute blackbody TR & W.");
  }

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    if (globals::nbfcontinua > 0) {
      // build the O(1) lookup used by get_allcontindex(): for each continuum in the nu_edge-sorted
      // allcont list, record its position under the allphixstargets (element/ion/level/target) ordering
      auto temp_allcontindex = MPI_shared_array<int>(globals::nbfcontinua, -1);
      if (globals::rank_in_node == 0) {
        for (int allcontindex = 0; allcontindex < globals::nbfcontinua; allcontindex++) {
          const auto allphixstargetindex = get_allphixstargetindex(globals::allcont.uniquelevelindex[allcontindex],
                                                                   globals::allcont.phixstargetindex[allcontindex]);
          temp_allcontindex[allphixstargetindex] = allcontindex;
        }
      }
      MPI_Barrier_node();
      allcontindex_of_allphixstargetindex = std::move(temp_allcontindex);
    }

    const auto bfestimcount = std::ssize(globals::bfestim_nu_edge);
    prev_bfrate_normed = MPI_shared_array<float>(nonempty_npts_model * bfestimcount);
    if (globals::rank_in_node == 0) {
      // -1 marks a cell without a valid estimator. get_corrphotoioncoeff() then uses the integral.
      std::ranges::fill(prev_bfrate_normed, -1.);
    }
    MPI_Barrier_node();
    printlnlog("[info] mem_usage: detailed bf estimators for non-empty cells occupy {:.3f} MB (node shared memory)",
               nonempty_npts_model * bfestimcount * sizeof(float) / 1024. / 1024.);

    if constexpr (DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS) {
      bfrate_raw_node_shared = MPI_shared_array<double>(nonempty_npts_model * bfestimcount);
      bfrate_raw = bfrate_raw_node_shared.span();
      reserve_resize(bfrate_raw_packet_group, bfestimcount);
    } else {
      reserve_resize(bfrate_raw_this_rank, nonempty_npts_model * bfestimcount);
      bfrate_raw = bfrate_raw_this_rank;
    }

    printlnlog("[info] mem_usage: detailed bf estimator accumulators for non-empty cells occupy {:.3f} MB{}",
               nonempty_npts_model * bfestimcount * sizeof(double) / 1024. / 1024.,
               DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS ? " (node shared memory)" : "");
  }

  zero_estimators();

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    MPI_Barrier_node();
    if (globals::rank_in_node == 0) {
      std::ranges::fill(radfieldbin_solutions_W, -1.);
      std::ranges::fill(radfieldbin_solutions_T_R, -1.);
    }
    MPI_Barrier_node();
  }
}

auto get_Jblueindex(const int lineindex) -> int {
  // returns -1 if the line does not have a Jblue estimator
  if constexpr (!DETAILED_LINE_ESTIMATORS_ON) {
    return -1;
  }

  const int jblueindex = int_index_lowerbound(detailed_lineindices, lineindex);
  return (jblueindex < detailed_linecount && detailed_lineindices[jblueindex] == lineindex) ? jblueindex : -1;
}

auto get_Jb_lu(const int nonemptymgi, const int jblueindex) -> std::optional<double> {
  assert_always(jblueindex >= 0);
  assert_always(jblueindex < detailed_linecount);
  const auto& estimator = prev_Jb_lu_normed[nonemptymgi][jblueindex];
  if (estimator.contribcount < 0) {
    return std::nullopt;
  }
  return estimator.value;
}

// clear the estimators before a timestep
void zero_estimators() {
  std::ranges::fill(J_normfactor, -1.0);
  std::ranges::fill(J, 0.0);
  std::ranges::fill(nuJ, 0.0);

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() && DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS) {
    // each rank of the node clears its own slice of the node-shared array, and no rank adds to it before all are done
    const auto [nonemptymgi_bfindex_start, nonemptymgi_bfindex_count] =
        get_range_chunk(std::ssize(bfrate_raw), globals::node_nprocs, globals::rank_in_node);
    std::ranges::fill(bfrate_raw.subspan(nonemptymgi_bfindex_start, nonemptymgi_bfindex_count), 0.0);
    MPI_Barrier_node();
  } else {
    std::ranges::fill(bfrate_raw, 0.0);
  }

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    std::ranges::fill(radfieldbins.J_raw, 0.0);
    std::ranges::fill(radfieldbins.nuJ_raw, 0.0);
  }

  if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
    for (int nonemptymgi = 0; nonemptymgi < grid::get_nonempty_npts_model(); nonemptymgi++) {
      std::fill_n(Jb_lu_raw[nonemptymgi].data(), detailed_linecount, Jb_lu_estimator{.value = 0., .contribcount = 0});
    }
  }
}

// add the estimators that this rank collected for a packet group to the node-shared accumulators of its cell
void add_packet_group_bfrates_to_node_shared_accumulators(const ptrdiff_t cellcache_groupid) {
  if (cellcache_groupid < 0) {
    // the packets of the group that needs no cell cache collect no bound-free estimators
    assert_testmodeonly(std::ranges::all_of(bfrate_raw_packet_group, [](const double bfrate) { return bfrate == 0.; }));
    return;
  }
  // a group id of 0 or more is a nonemptymgi
  const auto bfestimcount = std::ssize(globals::bfestim_nu_edge);
  const auto bfrate_raw_cell = bfrate_raw.subspan(cellcache_groupid * bfestimcount, bfestimcount);
  for (auto bfestimindex = 0Z; bfestimindex < bfestimcount; bfestimindex++) {
    if (bfrate_raw_packet_group[bfestimindex] != 0.) {
      atomicadd_always(bfrate_raw_cell[bfestimindex], bfrate_raw_packet_group[bfestimindex]);
      bfrate_raw_packet_group[bfestimindex] = 0.;
    }
  }
}

DEVICE_FUNC void update_estimators(const ptrdiff_t nonemptymgi, const double distance_e_cmf, const double nu_cmf,
                                   const Phixslist& phixslist, const bool thickcell) {
  if (distance_e_cmf == 0) {
    return;
  }

  atomicadd(J[nonemptymgi], distance_e_cmf);
  atomicadd(nuJ[nonemptymgi], distance_e_cmf * nu_cmf);

  if (thickcell) {
    return;
  }

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    update_bfestimators(nonemptymgi, distance_e_cmf, nu_cmf, phixslist);
  }

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    const int binindex = select_bin(nu_cmf);

    if (binindex >= 0) {
      const auto nonemptymgi_binindex = (nonemptymgi * RADFIELDBINCOUNT) + binindex;
      atomicadd(radfieldbins.J_raw[nonemptymgi_binindex], distance_e_cmf);
      atomicadd(radfieldbins.nuJ_raw[nonemptymgi_binindex], distance_e_cmf * nu_cmf);
    }
  }
}

DEVICE_FUNC void update_lineestimator(const int nonemptymgi, const int lineindex, const double increment) {
  if constexpr (!DETAILED_LINE_ESTIMATORS_ON) {
    return;
  }

  const int jblueindex = get_Jblueindex(lineindex);
  if (jblueindex >= 0) {
    atomicadd(Jb_lu_raw[nonemptymgi][jblueindex].value, increment);
    atomicadd(Jb_lu_raw[nonemptymgi][jblueindex].contribcount, 1);
  }
}

// mean intensity J_nu [ergs/s/sr/cm2/Hz]
DEVICE_FUNC auto radfield(const double nu, const int nonemptymgi) -> double {
  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    if (globals::timestep >= *MULTIBIN_RADFIELD_FIRST_TIMESTEP) {
      const int binindex = select_bin(nu);
      if (binindex < 0) {
        return 0.;
      }
      const auto W = get_bin_W(nonemptymgi, binindex);
      // a negative W marks a bin with no fit, for example in a cell that was thick in the last timestep
      if (W >= 0.) {
        return W * planck(nu, get_bin_T_R(nonemptymgi, binindex));
      }
    }
  }
  // full spectrum fit to a single dilute blackbody
  return grid::W_allcells[nonemptymgi] * planck(nu, grid::TR_allcells[nonemptymgi]);
}

void write_timestep_text() { radfieldfile.write_timestep_text(); }

// Fit the radiation field parameters of one cell to the estimators accumulated over the last timestep:
// the full-spectrum diluted blackbody (W, T_R), and with a value of MULTIBIN_RADFIELD_FIRST_TIMESTEP a separate (W,
// T_R) per frequency bin.
void fit_parameters(const int nonemptymgi, const int timestep) {
  set_params_fullspec(nonemptymgi, timestep);
  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    assert_always(J_normfactor[nonemptymgi] >= 0.);

    double J_bin_sum = 0.;
    for (int binindex = 0; binindex < RADFIELDBINCOUNT; binindex++) {
      J_bin_sum += get_bin_J(nonemptymgi, binindex);
    }
    const auto mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);

    if (J[nonemptymgi] > 0.) {
      printlnlog(
          "timestep {} cell {}: radfield bins sum to J of {:g} ({:.1f}% of total J). Finding parameters for {} bins...",
          timestep, mgi, J_bin_sum, 100. * J_bin_sum / J[nonemptymgi], RADFIELDBINCOUNT);
    } else {
      printlnlog("At timestep {} cell {} has no radiation. The sum of J for the {} bins is {:g}.", timestep, mgi,
                 RADFIELDBINCOUNT, J_bin_sum);
    }

    int count_T_R_min = 0;
    int count_T_R_max = 0;
    for (int binindex = 0; binindex < RADFIELDBINCOUNT; binindex++) {
      const double nu_lower = get_bin_nu_lower(binindex);
      const double nu_upper = get_bin_nu_upper(binindex);
      const double J_bin = get_bin_J(nonemptymgi, binindex);
      float T_R_bin = -1.;
      float W_bin = -1.;

      if (J_bin > 0) {
        if (binindex == RADFIELDBINCOUNT - 1) {
          T_R_bin = grid::Te_allcells[nonemptymgi];
        } else {
          T_R_bin = find_bin_T_R(nonemptymgi, binindex);
          if (T_R_bin <= bins_T_R_min) {
            count_T_R_min++;
          } else if (T_R_bin >= bins_T_R_max) {
            count_T_R_max++;
          }
        }
        double planck_integral_result = calculate_planck_integral(T_R_bin, nu_lower, nu_upper, false);

        W_bin = static_cast<float>(J_bin / planck_integral_result);

        if (W_bin > 1e4 || !std::isfinite(W_bin)) {
          const auto W_bin_first = W_bin;
          planck_integral_result = calculate_planck_integral(bins_T_R_max, nu_lower, nu_upper, false);
          W_bin = static_cast<float>(J_bin / planck_integral_result);
          if (W_bin > 1e4) {
            printlnlog(
                "[warning] cell {} ts {} bin {}: W {:g} too high or non-finite (T_R {:7.1f} [K], J_bin {:g}) and W "
                "{:g} still too high after retry at T_R_max {:g} [K]. Zeroing bin (T_R set to sentinel -99)",
                mgi, timestep, binindex, W_bin_first, T_R_bin, J_bin, W_bin, bins_T_R_max);
            T_R_bin = -99.;
            W_bin = 0.;
          } else {
            printlnlog(
                "[warning] cell {} ts {} bin {}: W {:g} too high or non-finite (T_R {:7.1f} [K], J_bin {:g}); "
                "continuing with W {:g} at T_R_max {:g} [K]",
                mgi, timestep, binindex, W_bin_first, T_R_bin, J_bin, W_bin, bins_T_R_max);
            T_R_bin = bins_T_R_max;
          }
        }
      } else {
        T_R_bin = 0.;
        W_bin = 0.;
      }

      const auto nonemptymgi_binindex = (static_cast<ptrdiff_t>(nonemptymgi) * RADFIELDBINCOUNT) + binindex;
      radfieldbin_solutions_T_R[nonemptymgi_binindex] = T_R_bin;
      radfieldbin_solutions_W[nonemptymgi_binindex] = W_bin;
    }

    if (count_T_R_min > 0 || count_T_R_max > 0) {
      printlnlog(
          "[warning] timestep {} cell {}: Some bin T_R values were clamped. {} bins at T_R=T_R_min={} and {} bins at "
          "T_R=T_R_max={}",
          timestep, mgi, count_T_R_min, bins_T_R_min, count_T_R_max, bins_T_R_max);
    }

    write_to_file(nonemptymgi, timestep);
  }
}

void set_J_normfactor(const int nonemptymgi, const double normfactor) { J_normfactor[nonemptymgi] = normfactor; }

// A cell without a bin fit in this timestep must not keep the fit of an older timestep
void invalidate_bin_fits(const int nonemptymgi) {
  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    std::ranges::fill(radfieldbin_solutions_W.span().subspan(static_cast<ptrdiff_t>(nonemptymgi) * RADFIELDBINCOUNT,
                                                             RADFIELDBINCOUNT),
                      -1.);
  }
  // the grey transport collects no line estimators, and an LTE timestep does not use them
  for (int i = 0; i < detailed_linecount; i++) {
    prev_Jb_lu_normed[nonemptymgi][i] = {.value = 0., .contribcount = -1};
  }
  if (detailed_linecount > 0 && !globals::lte_iteration) {
    printlnlog(
        "[info] cell {} has no line estimators at timestep {}, so the macro-atom uses the radiation field model for "
        "its {} detailed lines until the cell has new estimators",
        grid::get_mgi_of_nonemptymgi(nonemptymgi), globals::timestep, detailed_linecount);
  }
}

void normalise_J(const int nonemptymgi, const double estimator_normfactor_over4pi) {
  assert_always(std::isfinite(J[nonemptymgi]));
  J[nonemptymgi] *= estimator_normfactor_over4pi;
  for (int i = 0; i < detailed_linecount; i++) {
    prev_Jb_lu_normed[nonemptymgi][i].value = Jb_lu_raw[nonemptymgi][i].value * estimator_normfactor_over4pi;
    prev_Jb_lu_normed[nonemptymgi][i].contribcount = Jb_lu_raw[nonemptymgi][i].contribcount;
  }
}

void normalise_bf_estimators(const int nts, const int nts_prev, const double deltat) {
  // these conditions are the same on every rank, so all node ranks reach the barrier below together
  if (globals::lte_iteration) {
    return;
  }
  if (nts == globals::timestep_initial) {
    return;
  }
  if (globals::rank_in_node == 0) {
    const auto bfestimcount = std::ssize(globals::bfestim_nu_edge);
    const ptrdiff_t nonempty_npts_model = grid::get_nonempty_npts_model();
    for (auto nonemptymgi = 0Z; nonemptymgi < nonempty_npts_model; nonemptymgi++) {
      if (grid::thick_allcells[nonemptymgi] == grid::CellThickness::THICK) {
        // a thick cell collected no estimators in the last timestep. The cell can become thin in the coming grid
        // update. The packets must then not read the values of an older timestep, so mark them as invalid.
        for (int i = 0; i < bfestimcount; i++) {
          prev_bfrate_normed[(nonemptymgi * bfestimcount) + i] = -1.;
        }
        continue;
      }
      const auto mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
      const double deltaV =
          grid::get_modelcell_assocvolume_tmin(mgi) * pow3(globals::timesteps[nts_prev].mid / globals::tmin);
      const double estimator_normfactor = 1 / deltaV / deltat / globals::nprocs;
      for (int i = 0; i < bfestimcount; i++) {
        const auto nonemptymgi_bfindex = (nonemptymgi * bfestimcount) + i;
        prev_bfrate_normed[nonemptymgi_bfindex] =
            static_cast<float>(bfrate_raw[nonemptymgi_bfindex] * (estimator_normfactor / H));
      }
    }
  }
  // every rank on the node reads prev_bfrate_normed during the upcoming grid update, so
  // wait here for the node leader to finish writing the node-shared array
  MPI_Barrier_node();
}

[[gnu::pure]] [[nodiscard]] DEVICE_FUNC auto get_bfrate_estimator(const int element, const int lowerion,
                                                                  const int lower, const int phixstargetindex,
                                                                  const int nonemptymgi) -> double {
  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    const int allcontindex = get_allcontindex(element, lowerion, lower, phixstargetindex);
    if (allcontindex >= 0) {
      const auto bfestimindex = globals::allcont.bfestimindex[allcontindex];
      if (bfestimindex >= 0) {
        return prev_bfrate_normed[(nonemptymgi * std::ssize(globals::bfestim_nu_edge)) + bfestimindex];
      }
    }
  }

  return -1.;
}

void normalise_nuJ(const int nonemptymgi, const double estimator_normfactor_over4pi) {
  assert_always(std::isfinite(nuJ[nonemptymgi]));
  nuJ[nonemptymgi] *= estimator_normfactor_over4pi;
}

// Get the radiation temperature of a cell from the mean intensity alone, by equating J to the
// Stefan-Boltzmann law (T_J = (pi J / sigma)^1/4). The result is clamped to [MINTEMP, MAXTEMP].
auto get_T_J_from_J(const int nonemptymgi) -> float {
  const auto T_J = static_cast<float>(pow(J[nonemptymgi] * PI / STEBO, 1. / 4.));
  assert_always(std::isfinite(T_J));
  // Make sure that T is in the allowed temperature range.
  if (T_J > MAXTEMP) {
    printlnlog(
        "[warning] get_T_J_from_J: cell {} ts {}: T_J would be {:.1f} [K] > MAXTEMP. Clamping to MAXTEMP = {:.0f} [K]",
        grid::get_mgi_of_nonemptymgi(nonemptymgi), globals::timestep, T_J, MAXTEMP);
    return MAXTEMP;
  }
  if (T_J < MINTEMP) {
    printlnlog(
        "[warning] get_T_J_from_J: cell {} ts {}: T_J would be {:.1f} [K] < MINTEMP. Clamping to MINTEMP = {:.0f} [K]",
        grid::get_mgi_of_nonemptymgi(nonemptymgi), globals::timestep, T_J, MINTEMP);
    return MINTEMP;
  }
  return T_J;
}

// reduce and broadcast (allreduce) the estimators for J and nuJ in all bins
void reduce_estimators() {
  MPI_Allreduce_safe(J, MPI_SUM, MPI_COMM_WORLD);
  MPI_Allreduce_safe(nuJ, MPI_SUM, MPI_COMM_WORLD);

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    if constexpr (!DETAILED_BF_ESTIMATORS_NODE_SHARED_ACCUMULATORS) {
      // reduce all ranks on each node first, then reduce the node leaders, which are the only readers
      // this seems necessary to avoid congestion compared to a single MPI_Allreduce when using many ranks per node
      MPI_Reduce_safe(bfrate_raw, MPI_SUM, 0, globals::mpi_comm_node);
    }
    // a node-shared array already holds the sum of the node, and no rank adds to it after the reductions above
    if (globals::rank_in_node == 0) {
      MPI_Allreduce_safe(bfrate_raw, MPI_SUM, globals::mpi_comm_internode);
    }
  }

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    const auto sys_time_start_reduction = std::chrono::steady_clock::now();
    printlog("Reducing binned radiation field estimators");

    MPI_Allreduce_safe(radfieldbins.J_raw, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce_safe(radfieldbins.nuJ_raw, MPI_SUM, MPI_COMM_WORLD);

    const auto duration_reduction =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_reduction).count();
    printlnlog(" (took {:.1f} s)", duration_reduction);
  }

  if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
    const auto sys_time_start_reduction = std::chrono::steady_clock::now();
    printlog("Reducing detailed line estimators");

    for (int nonemptymgi = 0; nonemptymgi < grid::get_nonempty_npts_model(); nonemptymgi++) {
      for (int jblueindex = 0; jblueindex < detailed_linecount; jblueindex++) {
        MPI_Allreduce_safe(Jb_lu_raw[nonemptymgi][jblueindex].value, MPI_SUM, MPI_COMM_WORLD);
        MPI_Allreduce_safe(Jb_lu_raw[nonemptymgi][jblueindex].contribcount, MPI_SUM, MPI_COMM_WORLD);
      }
    }
    const auto duration_reduction =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_reduction).count();
    printlnlog(" (took {:.1f} s)", duration_reduction);
  }
}

// broadcast the radiation field parameters of the cells that belong to the root rank to all ranks. The caller
// puts a barrier after this call, so that the other ranks on a node read the shared arrays after the broadcast.
void do_MPI_Bcast(const ptrdiff_t nstart_nonempty, const ptrdiff_t ndo_nonempty, const int root,
                  const int root_node_id) {
  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    if (globals::rank_in_node == 0) {
      MPI_Bcast_safe(
          radfieldbin_solutions_W.subspan(nstart_nonempty * RADFIELDBINCOUNT, ndo_nonempty * RADFIELDBINCOUNT),
          root_node_id, globals::mpi_comm_internode);
      MPI_Bcast_safe(
          radfieldbin_solutions_T_R.subspan(nstart_nonempty * RADFIELDBINCOUNT, ndo_nonempty * RADFIELDBINCOUNT),
          root_node_id, globals::mpi_comm_internode);
    }
  }

  if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
    for (auto nonemptymgi = nstart_nonempty; nonemptymgi < (nstart_nonempty + ndo_nonempty); nonemptymgi++) {
      for (int jblueindex = 0; jblueindex < detailed_linecount; jblueindex++) {
        MPI_Bcast_safe(prev_Jb_lu_normed[nonemptymgi][jblueindex].value, root, MPI_COMM_WORLD);
        MPI_Bcast_safe(prev_Jb_lu_normed[nonemptymgi][jblueindex].contribcount, root, MPI_COMM_WORLD);
      }
    }
  }
}

void write_restart_data(FILE* gridsave_file) {
  printlog("binned radiation field and detailed lines, ");

  write_restart_values(gridsave_file, 30490824);  // special number marking the beginning of radfield data

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    write_restart_values(gridsave_file, RADFIELDBINCOUNT, RADFIELDBINS_NU_MIN, RADFIELDBINS_NU_MAX, bins_T_R_min,
                         bins_T_R_max);
    write_restart_array(gridsave_file, radfieldbin_solutions_W);
    write_restart_array(gridsave_file, radfieldbin_solutions_T_R);
  }

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    write_restart_values(gridsave_file, globals::nbfcontinua, static_cast<int>(std::ssize(globals::bfestim_nu_edge)));
    write_restart_array(gridsave_file, prev_bfrate_normed);
  }

  if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
    write_restart_values(gridsave_file, detailed_linecount);
    write_restart_array(gridsave_file, detailed_lineindices);
    for (ptrdiff_t nonemptymgi = 0; nonemptymgi < grid::get_nonempty_npts_model(); nonemptymgi++) {
      write_restart_array(gridsave_file, prev_Jb_lu_normed[nonemptymgi]);
    }
  }
  write_restart_values(gridsave_file, 42809403);  // special number marking the end of radfield data
}

void read_restart_data(FILE* gridsave_file) {
  printlnlog("Reading restart data for radiation field");

  int code_check = 0;
  read_restart_values(gridsave_file, code_check);
  assert_always(code_check == 30490824);

  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    int bincount_in = 0;
    double nu_min_in{NAN};
    double nu_max_in{NAN};
    double T_R_min_in{NAN};
    double T_R_max_in{NAN};
    read_restart_values(gridsave_file, bincount_in, nu_min_in, nu_max_in, T_R_min_in, T_R_max_in);
    if (bincount_in != RADFIELDBINCOUNT || nu_min_in != RADFIELDBINS_NU_MIN || nu_max_in != RADFIELDBINS_NU_MAX ||
        T_R_min_in != bins_T_R_min || T_R_max_in != bins_T_R_max) {
      fatal_crash(
          "gridsave file specifies {} bins, nu_min {:g} nu_max {:g} T_R_min {:g} T_R_max {:g}, but this simulation has "
          "{} bins, nu_min {:g} nu_max {:g} T_R_min {:g} T_R_max {:g}",
          bincount_in, nu_min_in, nu_max_in, T_R_min_in, T_R_max_in, RADFIELDBINCOUNT, RADFIELDBINS_NU_MIN,
          RADFIELDBINS_NU_MAX, bins_T_R_min, bins_T_R_max);
    }
    read_restart_array(gridsave_file, radfieldbin_solutions_W);
    read_restart_array(gridsave_file, radfieldbin_solutions_T_R);
  }

  if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
    int nbfcontinua_in = 0;
    int bfestimcount_in = 0;
    read_restart_values(gridsave_file, nbfcontinua_in, bfestimcount_in);
    assert_always(nbfcontinua_in == globals::nbfcontinua);
    assert_always(bfestimcount_in == std::ssize(globals::bfestim_nu_edge));
    read_restart_array(gridsave_file, prev_bfrate_normed);
  }

  if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
    int detailed_linecount_in = 0;
    read_restart_values(gridsave_file, detailed_linecount_in);
    if (detailed_linecount_in != detailed_linecount) {
      fatal_crash("gridsave file specifies {} detailed lines but this simulation has {}.", detailed_linecount_in,
                  detailed_linecount);
    }
    std::vector<int> detailed_lineindices_in(detailed_lineindices.size());
    read_restart_array(gridsave_file, detailed_lineindices_in);
    if (detailed_lineindices_in != detailed_lineindices) {
      fatal_crash("gridsave file specifies a different set of detailed lines than this simulation.");
    }
    for (auto nonemptymgi = 0Z; nonemptymgi < grid::get_nonempty_npts_model(); nonemptymgi++) {
      read_restart_array(gridsave_file, prev_Jb_lu_normed[nonemptymgi]);
    }
  }
  read_restart_values(gridsave_file, code_check);
  assert_always(code_check == 42809403);
}

}  // namespace radfield
