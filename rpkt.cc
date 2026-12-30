// r-packet (UVOIR photon packet) propagation: bound-free and free-free continuum opacity,
// distances to the next line or continuum event, and the interaction events themselves
// (electron scattering, continuum absorption, and line absorption into a macro-atom).

#include "rpkt.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <span>
#include <tuple>
#include <type_traits>
#include <vector>

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "globals.h"
#include "grid.h"
#include "kpkt.h"
#include "ltepop.h"
#include "macroatom.h"
#include "mpi_logging.h"
#include "packet.h"
#include "radfield.h"
#include "random.h"
#include "sn3d.h"
#include "stats.h"
#include "vectors.h"
#include "vpkt.h"

static_assert(!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() >= 0.,
              "RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY must be >= 0. if set");
static_assert(!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() ||
                  RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() <= 1.,
              "RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY must <= 1.0 if set");

static_assert(!RPKT_USE_BINNED_OPACITIES || !VPKT_ON, "RPKT_USE_BINNED_OPACITIES is not compatible with VPKT_ON");

static_assert(!POL_ON || DIPOLE,
              "DIPOLE must be true if POL_ON is true, because the Stokes parameters of an electron scattering use the "
              "dipole phase function");

static_assert(BINNED_OPACITY_LINE_WEIGHT == BinnedOpacityLineWeight::EXPANSION || expopac_linebinned_weights_permitted,
              "LINEBINNEDCAPPED and LINEBINNED with a nonzero RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY need "
              "RPKT_USE_BINNED_OPACITIES or THERMAL_EMISSION_AT_LINE_FREQUENCIES");

static_assert(!THERMAL_EMISSION_AT_LINE_FREQUENCIES || RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value_or(0.F) > 0.F,
              "THERMAL_EMISSION_AT_LINE_FREQUENCIES needs a nonzero RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY");

// a line emits the fraction 1 - exp(-tau) of its thermal emission, which it absorbs from a packet that crosses it. The
// binned opacity must absorb the same fraction, and a line-by-line r-packet does so with every weight.
static_assert(!THERMAL_EMISSION_AT_LINE_FREQUENCIES || !RPKT_USE_BINNED_OPACITIES ||
                  BINNED_OPACITY_LINE_WEIGHT == BinnedOpacityLineWeight::EXPANSION,
              "THERMAL_EMISSION_AT_LINE_FREQUENCIES with RPKT_USE_BINNED_OPACITIES needs the EXPANSION weight of "
              "BINNED_OPACITY_LINE_WEIGHT");

static_assert(THERMAL_EMISSION_LINES_PER_SEGMENT > 0, "THERMAL_EMISSION_LINES_PER_SEGMENT must be > 0");

// the bin walk of RPKT_USE_BINNED_OPACITIES passes lines without the line estimators
static_assert(!DETAILED_LINE_ESTIMATORS_ON || !RPKT_USE_BINNED_OPACITIES,
              "DETAILED_LINE_ESTIMATORS_ON needs line-by-line r-packets");

static_assert(LINE_BINNED_CAPPED_TAU_MAX > 0., "LINE_BINNED_CAPPED_TAU_MAX must be > 0");

namespace {
// cumulative integral over the bins of the true absorption kappa times the Planck function, per non-empty cell.
// kappa is RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY times the line kappa, plus the free-free kappa, plus the
// heating fraction of the bound-free kappa.
MPI_shared_array<double> thermal_emission_cumulative{};

// The line part of the same integral for each bin, not cumulative. Only THERMAL_EMISSION_AT_LINE_FREQUENCIES fills
// it, with the Planck function at the frequency of each line (see get_line_thermal_emission_weight()).
MPI_shared_array<double> thermal_emission_line_part{};

// The largest weight nu B_nu (1 - exp(-tau)) of the lines of each bin of each non-empty cell, rounded up to a normal
// float: the envelope of the rejection method of sample_thermal_emission_line(). Only
// THERMAL_EMISSION_AT_LINE_FREQUENCIES fills it.
MPI_shared_array<float> thermal_emission_line_weight_max{};

// The segment table. The lines of each bin form segments of THERMAL_EMISSION_LINES_PER_SEGMENT lines in the order of
// the line list. For each segment of each non-empty cell, the fraction of the summed line weights of the bin that is
// in the lines of the bin up to the end of the segment. Only THERMAL_EMISSION_AT_LINE_FREQUENCIES fills it.
MPI_shared_array<float> bin_line_thermal_emission_fraction_to_segment_end{};

// the index of the first line of each bin in the line list, and the end of the last bin as the last entry
MPI_shared_array<int> expopac_bin_first_lineindex{};

// the index of the first segment of each bin, and the number of segments of one cell as the last entry
MPI_shared_array<int> expopac_bin_first_segmentindex{};

// The weight of a line with the Sobolev optical depth tau_line in the binned opacity of its wavelength bin,
// kappa = sum of (lambda / delta_lambda) * weight / (c t rho). BINNED_OPACITY_LINE_WEIGHT selects the weight.
[[nodiscard]] DEVICE_FUNC auto get_binned_opacity_line_weight(const double tau_line) -> double {
  if constexpr (BINNED_OPACITY_LINE_WEIGHT == BinnedOpacityLineWeight::EXPANSION) {
    return -std::expm1(-tau_line);
  } else if constexpr (BINNED_OPACITY_LINE_WEIGHT == BinnedOpacityLineWeight::LINEBINNEDCAPPED) {
    // this argument order keeps a NaN
    return std::min(tau_line, LINE_BINNED_CAPPED_TAU_MAX);
  } else {
    return tau_line;
  }
}

// The Sobolev optical depth of a line of globals::linelist with the level populations levelpops at the proper time
// proper_time_since_explosion. A population inversion gives zero.
[[nodiscard]] DEVICE_FUNC auto get_tau_sobolev(const int lineindex, const std::span<const double> levelpops,
                                               const double proper_time_since_explosion) -> double {
  const double n_l = levelpops[globals::linelist.uniquelevelindex_lower[lineindex]];
  const double n_u = levelpops[globals::linelist.uniquelevelindex_upper[lineindex]];
  return std::max(((globals::linelist.B_lu[lineindex] * n_l) - (globals::linelist.B_ul[lineindex] * n_u)) *
                      HCLIGHTOVERFOURPI * proper_time_since_explosion,
                  0.);
}

// The thermal emission of a line per unit volume, time, and solid angle, without the factor 1 / (c t):
// nu B_nu(nu, T_e) (1 - exp(-tau)). This is also the EXPANSION weight of the line in the binned opacity (see the
// static_assert on BINNED_OPACITY_LINE_WEIGHT). In LTE, it is the Sobolev escape probability (1 - exp(-tau)) / tau
// times the line emission n_u A_ul h nu / (4 pi), because n_u A_ul / (n_l B_lu - n_u B_ul) = B_nu and
// tau = (n_l B_lu - n_u B_ul) h c t / (4 pi) (see THERMAL_EMISSION_AT_LINE_FREQUENCIES).
[[nodiscard]] DEVICE_FUNC auto get_line_thermal_emission_weight(const int lineindex, const double tau_line,
                                                                const double T_e) -> double {
  const auto nu_line = globals::linelist.nu[lineindex];
  return nu_line * -std::expm1(-tau_line) * radfield::planck(nu_line, T_e);
}

// The first line of a wavelength bin in the line list, which has descending frequencies. The bins of
// calculate_binned_opacities() hold the lines with nu_lower <= nu < nu_upper, and the first bin also holds a line
// at its upper edge.
[[nodiscard]] DEVICE_FUNC auto get_expopac_bin_first_lineindex(const ptrdiff_t binindex) -> int {
  const auto nu_upper = get_expopac_bin_nu_upper(binindex);
  const auto first_line = (binindex == 0)
                              ? std::ranges::lower_bound(globals::linelist.nu, nu_upper, std::ranges::greater{})
                              : std::ranges::upper_bound(globals::linelist.nu, nu_upper, std::ranges::greater{});
  return static_cast<int>(first_line - globals::linelist.nu.begin());
}

// The factor that converts the sum of the line weights nu B_nu w of a bin into the line part of the thermal emission
// per unit mass: the thermalised fraction over c t_mid rho. The weights have the Sobolev optical depths of the proper
// time, and the thermal emission per unit mass is for the rest frame, so the Lorentz factor converts the path length
// (see calculate_binned_opacities()).
[[nodiscard]] DEVICE_FUNC auto get_line_thermal_emission_factor(const int nonemptymgi) -> double {
  const auto t_mid = globals::timesteps[globals::timestep].mid;
  return RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value_or(0.F) * grid::get_lorentz_factor(nonemptymgi) /
         (CLIGHT * t_mid * grid::get_rho(nonemptymgi));
}

// Select a line of the wavelength bin binindex with a probability proportional to its thermal emission (see
// THERMAL_EMISSION_AT_LINE_FREQUENCIES and THERMAL_EMISSION_LINES_PER_SEGMENT). bin_line_thermal_emission is the line
// part of the thermal emission of the bin from calculate_binned_opacities(), which summed the same weights in the
// same order and stored the largest weight and the segment table.
[[nodiscard]] DEVICE_FUNC auto sample_thermal_emission_line(const int nonemptymgi, const ptrdiff_t binindex,
                                                            const double bin_line_thermal_emission,
                                                            rngstate_type& rngstate) -> int {
  const auto& cacheslot = get_cellcache(nonemptymgi);
  assert_always(cacheslot.nonemptymgi == nonemptymgi);
  const auto levelpops = std::span<const double>{cacheslot.alllevels_pops};
  const auto proper_time_since_explosion =
      globals::timesteps[globals::timestep].mid / grid::get_lorentz_factor(nonemptymgi);
  const auto T_e = grid::Te_allcells[nonemptymgi];
  const auto get_line_weight = [&](const int lineindex) {
    return get_line_thermal_emission_weight(lineindex,
                                            get_tau_sobolev(lineindex, levelpops, proper_time_since_explosion), T_e);
  };
  // the sum of the weights nu B_nu (1 - exp(-tau)) of the lines of the bin
  const double bin_line_weight_sum = bin_line_thermal_emission / get_line_thermal_emission_factor(nonemptymgi);
  const int first_lineindex = expopac_bin_first_lineindex[binindex];
  const int nlines_in_bin = expopac_bin_first_lineindex[binindex + 1] - first_lineindex;
  assert_testmodeonly(nlines_in_bin > 0);

  // The rejection method proposes each line of the bin with the same probability and accepts the proposal with the
  // probability weight / largest weight. It needs nlines_in_bin * largest weight / weight sum proposals on average.
  // The segment method reads half of the THERMAL_EMISSION_LINES_PER_SEGMENT lines of a full segment on average. A
  // proposal reads the line list at a random position, which takes about as long as six lines in sequence.
  constexpr double rejection_proposal_cost_in_lines = 6.;
  const double line_weight_max = thermal_emission_line_weight_max[(nonemptymgi * expopac_nbins) + binindex];
  const double expected_proposals = nlines_in_bin * line_weight_max / bin_line_weight_sum;
  if (expected_proposals * rejection_proposal_cost_in_lines <= THERMAL_EMISSION_LINES_PER_SEGMENT / 2.) {
    // after the limit, the segment method selects the line, and it stops the run if no line has emission
    for (auto nproposals = 0Z; nproposals < 8Z * THERMAL_EMISSION_LINES_PER_SEGMENT; nproposals++) {
      const int lineindex =
          first_lineindex + std::min(static_cast<int>(rng_uniform(rngstate) * nlines_in_bin), nlines_in_bin - 1);
      // the strict comparison rejects each line without emission
      if (rng_uniform(rngstate) * line_weight_max < get_line_weight(lineindex)) {
        return lineindex;
      }
    }
  }

  // the segment from the cumulative fractions of the bin, and then a line of the segment from its weights
  const ptrdiff_t bin_first_segmentindex = expopac_bin_first_segmentindex[binindex];
  const ptrdiff_t nsegments_in_bin = expopac_bin_first_segmentindex[binindex + 1] - bin_first_segmentindex;
  const ptrdiff_t nsegments_per_cell = expopac_bin_first_segmentindex[expopac_nbins];
  const std::span<const float> fraction_to_segment_end = bin_line_thermal_emission_fraction_to_segment_end.subspan(
      (nonemptymgi * nsegments_per_cell) + bin_first_segmentindex, nsegments_in_bin);
  const float sampled_fraction = rng_uniform(rngstate);
  const auto segmentindex_in_bin =
      std::min(index_upperbound(fraction_to_segment_end, sampled_fraction), nsegments_in_bin - 1);
  const double fraction_before_segment =
      (segmentindex_in_bin > 0) ? fraction_to_segment_end[segmentindex_in_bin - 1] : 0.;
  // the sampled position within the summed weights of the lines of the segment
  const double sampled_line_thermal_emission_weight =
      (sampled_fraction - fraction_before_segment) * bin_line_weight_sum;
  const int segment_first_lineindex =
      first_lineindex + static_cast<int>(segmentindex_in_bin * THERMAL_EMISSION_LINES_PER_SEGMENT);
  const int segment_end_lineindex =
      segment_first_lineindex +
      std::min(THERMAL_EMISSION_LINES_PER_SEGMENT, first_lineindex + nlines_in_bin - segment_first_lineindex);

  double cumulative_line_thermal_emission_weight = 0.;
  int last_lineindex_with_emission = -1;
  for (int lineindex = segment_first_lineindex; lineindex < segment_end_lineindex; lineindex++) {
    const auto line_thermal_emission_weight = get_line_weight(lineindex);
    cumulative_line_thermal_emission_weight += line_thermal_emission_weight;
    if (line_thermal_emission_weight > 0.) {
      if (cumulative_line_thermal_emission_weight > sampled_line_thermal_emission_weight) {
        return lineindex;
      }
      last_lineindex_with_emission = lineindex;
    }
  }
  // rounding kept the sum below the sampled weight
  assert_always(last_lineindex_with_emission >= 0);
  return last_lineindex_with_emission;
}

// get the comoving-frame frequency that the packet will have redshifted to at the abort distance (the cell
// boundary or the end of the timestep, whichever is nearer). The caller turns this into a frequency change
// per unit distance for the linear interpolation along the path.
// The move is done in two halves to give bit-identical results to the two half-steps in do_rpkt_step().
auto get_nu_cmf_abort(const Vec3d& pos, const Vec3d& dir, const double prop_time, const double nu_rf,
                      const double abort_dist) -> double {
  const auto half_abort_dist = abort_dist / 2.;
  const auto abort_time = prop_time + (half_abort_dist / CLIGHT_PROP) + (half_abort_dist / CLIGHT_PROP);

  const Vec3d abort_pos{
      pos[0] + (dir[0] * half_abort_dist) + (dir[0] * half_abort_dist),
      pos[1] + (dir[1] * half_abort_dist) + (dir[1] * half_abort_dist),
      pos[2] + (dir[2] * half_abort_dist) + (dir[2] * half_abort_dist),
  };

  const double nu_cmf_abort = nu_rf * calculate_doppler_nucmf_on_nurf(abort_pos, dir, abort_time);

  return nu_cmf_abort;
}

// Find the first line or continuum event before nu_cmf_abort or abort_dist.
// Return the distance, the next line index, the flag for a line event and the optical depth of the lines already
// passed.
auto get_possible_event(const int nonemptymgi, const Packet& pkt, const ContinuumOpacity& chi_rpkt_cont,
                        MacroAtomState& mastate,
                        const double tau_rnd,  // random optical depth until which the packet travels
                        const double abort_dist,  // maximal travel distance before packet leaves cell or timestep ends
                        const double nu_cmf_abort, const double dnu_on_dl, const double doppler,
                        const globals::TransitionLines& linelist) -> std::tuple<double, int, bool, double> {
  static_assert(USE_RELATIVISTIC_DOPPLER_SHIFT || CLIGHT_PROP == CLIGHT,
                "the line distances from the start of the path need CLIGHT_PROP == CLIGHT");
  const double chi_cont = chi_rpkt_cont.total() * doppler;
  const auto& cacheslot = get_cellcache(nonemptymgi);
  assert_testmodeonly(cacheslot.nonemptymgi == nonemptymgi);
  const auto levelpops = std::span<const double>{cacheslot.alllevels_pops};
  const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);
  auto next_trans = pkt.next_trans;
  double tau_lines = 0.;  // the sum of the Sobolev optical depths of the passed lines
  double dist = 0.;  // the distance to the last passed line

  while (true) {
    // a negative index if no line remains
    const int lineindex = closest_transition(pkt.nu_cmf, next_trans, linelist.nu);

    if (lineindex < 0) [[unlikely]] {
      // no line interaction possible - check whether continuum process occurs in cell
      if (tau_rnd - tau_lines > chi_cont * abort_dist) {
        // no continuum event before abort_dist
        return {std::numeric_limits<double>::max(), next_trans, false, tau_lines};
      }

      // not before the last passed line. A NaN stays a NaN, so that do_rpkt_step() stops.
      return {std::max((tau_rnd - tau_lines) / chi_cont, dist), globals::nlines + 1, false, tau_lines};
    }

    const double nu_trans = linelist.nu[lineindex];
    const double dist_line = get_linedistance(pkt.prop_time, pkt.nu_cmf, nu_trans, dnu_on_dl);
    assert_testmodeonly(dist_line >= dist);

    // a NaN also takes this branch
    if (!(tau_rnd - tau_lines > chi_cont * dist_line)) {
      // continuum process occurs before the line
      return {std::max((tau_rnd - tau_lines) / chi_cont, dist), lineindex, false, tau_lines};
    }

    if (nu_trans < nu_cmf_abort) [[unlikely]] {
      // the packet does not reach the line
      return {std::numeric_limits<double>::max(), lineindex, false, tau_lines};
    }

    // the time of the resonance
    const double t_line = pkt.prop_time + (dist_line / CLIGHT_PROP);
    const double proper_time_since_explosion = t_line / lorentz_factor;
    const int uniquelevelindex_upper = linelist.uniquelevelindex_upper[lineindex];
    const double n_l = levelpops[linelist.uniquelevelindex_lower[lineindex]];
    const double n_u = levelpops[uniquelevelindex_upper];
    // the Sobolev optical depth. A population inversion gives zero.
    const double tau_line = std::max(((linelist.B_lu[lineindex] * n_l) - (linelist.B_ul[lineindex] * n_u)) *
                                         HCLIGHTOVERFOURPI * proper_time_since_explosion,
                                     0.);

    if constexpr (DETAILED_LINE_ESTIMATORS_ON) {
      // e_cmf / nu_cmf does not change along the path
      radfield::update_lineestimator(nonemptymgi, lineindex,
                                     proper_time_since_explosion * CLIGHT * pkt.e_cmf / pkt.nu_cmf);
    }

    if (tau_rnd - tau_lines <= (chi_cont * dist_line) + tau_line) {
      // bound-bound process occurs
      const auto element = linelist.elementindex[lineindex];
      const auto ion = linelist.ionindex[lineindex];
      const auto upper = uniquelevelindex_upper - get_ionuniquelevelindexstart(element, ion);

      mastate = {.element = element, .ion = ion, .level = upper, .activatingline = lineindex};

      // the next step starts after this line, so that the packet cannot scatter in it again
      return {dist_line, lineindex + 1, true, tau_lines};
    }

    // continue past the line
    tau_lines += tau_line;
    dist = dist_line;
    next_trans = lineindex + 1;
  }
}

// Return the index of the first line on the path in the bin, or the size of the list if there is no such line.
constexpr auto first_line_in_bin(const std::span<const double> linelistnu, const ptrdiff_t binindex,
                                 const double nu_cmf, const int next_trans, const double nu_cmf_abort) -> int {
  // calculate_expansion_opacities() assigns a line on a shared edge to the bin at the higher frequency.
  const auto nu_upper = get_expopac_bin_nu_upper(binindex);
  const auto first_line =
      binindex > 0 && nu_cmf >= nu_upper
          ? std::ranges::upper_bound(linelistnu, nu_upper, std::ranges::greater{})
          : std::ranges::lower_bound(linelistnu, std::min(nu_cmf, nu_upper), std::ranges::greater{});
  // Keep the line position of the packet to exclude its emission line.
  const auto lineindex = std::max(next_trans, static_cast<int>(first_line - linelistnu.begin()));
  const auto nlines = static_cast<int>(linelistnu.size());
  const auto nu_lower = std::max(get_expopac_bin_nu_lower(binindex), nu_cmf_abort);
  return lineindex < nlines && linelistnu[lineindex] >= nu_lower ? lineindex : nlines;
}

static_assert([] {
  constexpr auto last_bin = expopac_nbins - 1;
  // the frequency at a distance in bin widths from the lower wavelength edge of the last bin
  constexpr auto nu = [](const double binwidths_from_edge) {
    return 1e8 * CLIGHT /
           (expopac_lambdamin + ((static_cast<double>(last_bin) + binwidths_from_edge) * expopac_deltalambda));
  };
  // a line on the edge, a line in the last bin, and a line beyond the last bin
  constexpr std::array lines{nu(0.), nu(0.25), nu(1.25)};
  return first_line_in_bin(lines, last_bin, nu(0.5), -1, nu(6.)) == 3 &&
         first_line_in_bin(lines, last_bin, nu(0.), -1, nu(6.)) == 1 &&
         first_line_in_bin(lines, last_bin, nu(0.), -1, nu(0.125)) == 3 &&
         first_line_in_bin(lines, last_bin, nu(0.25), 2, nu(6.)) == 3;
}());

}  // anonymous namespace

// NOLINTNEXTLINE(misc-const-correctness): get_rngstate() needs a Packet that is not const on the GPU
auto get_possible_event_expansion_opacity(const int nonemptymgi, Packet& pkt, const ContinuumOpacity& chi_rpkt_cont,
                                          MacroAtomState& mastate, const double tau_rnd, const double abort_dist,
                                          const double nu_cmf_abort, const double dnu_on_dl, const double doppler)
    -> std::tuple<double, bool> {
  auto pos = pkt.pos;
  const auto nu_rf = pkt.nu_rf;
  auto nu_cmf = pkt.nu_cmf;
  const auto e_rf = pkt.e_rf;
  auto e_cmf = pkt.e_cmf;
  auto prop_time = pkt.prop_time;

  assert_always(get_cellcache(nonemptymgi).nonemptymgi == nonemptymgi);
  double dist = 0.;
  double tau = 0.;
  // -1 means below the wavelength grid, in which case there is continuum opacity but no binned opacity
  const auto binindex_start =
      std::max(get_linearbinindex(1e8 * CLIGHT / nu_cmf, expopac_lambdamin, expopac_deltalambda), -1Z);

  if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
    // A line position next_trans >= 0 means that the packet is in the bin of the line that emitted it, which is the
    // line before next_trans. In an empty or a thick cell, the packet passes lines without the walk, so it can be
    // past the red edge of that bin or past lines of that bin.
    if (pkt.next_trans >= 0) {
      if (get_linearbinindex(1e8 * CLIGHT / globals::linelist.nu[std::max(pkt.next_trans - 1, 0)], expopac_lambdamin,
                             expopac_deltalambda) != binindex_start) {
        pkt.next_trans = -1;
      } else {
        // the first line at or below the comoving frequency
        const auto first_line_ahead = std::ranges::lower_bound(globals::linelist.nu, nu_cmf, std::ranges::greater{});
        pkt.next_trans = std::max(pkt.next_trans, static_cast<int>(first_line_ahead - globals::linelist.nu.begin()));
      }
    }
  }

  for (auto binindex = binindex_start; binindex < expopac_nbins; binindex++) {
    // binindex could be -1, in which case we have only the continuum opacity and no binned opacity
    const auto next_bin_edge_nu = (binindex < 0) ? get_expopac_bin_nu_upper(0) : get_expopac_bin_nu_lower(binindex);
    const auto binedgedist = get_linedistance(prop_time, nu_cmf, next_bin_edge_nu, dnu_on_dl);

    const double chi_cont = chi_rpkt_cont.total() * doppler;
    double chi_bb_expansionopac = 0.;
    if (binindex >= 0) {
      // opacity in units of [cm^2/g]
      const auto kappa = expansionopacities[(nonemptymgi * expopac_nbins) + binindex];
      // absorption coefficient in units of [1/cm]
      chi_bb_expansionopac =
          kappa * grid::get_rho(nonemptymgi) * get_expopac_pathfactor(prop_time, next_bin_edge_nu, dnu_on_dl);
    }

    const double chi_tot = chi_cont + chi_bb_expansionopac;

    double tau_bin = chi_tot * binedgedist;
    const double distance_in_bin = std::min(binedgedist, abort_dist - dist);
    if constexpr (RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()) {
      if (THERMAL_EMISSION_AT_LINE_FREQUENCIES && pkt.next_trans >= 0) {
        // The packet is in the bin of the line that emitted it, so the walk through the rest of this bin is line by
        // line from next_trans, with the Sobolev optical depth of each line at its resonance. The lines behind the
        // packet are then excluded, and the optical depth of each line ahead is the same for any division of the path
        // into steps. The binned opacity of the bin would include the lines behind the packet.
        assert_testmodeonly(dist == 0.);
        const auto [edist_in_bin, next_trans_after_bin, event_is_boundbound, tau_lines] =
            get_possible_event(nonemptymgi, pkt, chi_rpkt_cont, mastate, tau_rnd - tau, distance_in_bin,
                               std::max(next_bin_edge_nu, nu_cmf_abort), dnu_on_dl, doppler, globals::linelist);
        // nlines + 1 marks a continuum event after the last line
        pkt.next_trans = std::min(next_trans_after_bin, globals::nlines);
        if (!(edist_in_bin > distance_in_bin)) {
          return {edist_in_bin, event_is_boundbound};
        }
        if (distance_in_bin < binedgedist) {
          // the step ends inside the bin, so the packet keeps its line position
          return {std::numeric_limits<double>::max(), false};
        }
        // the packet passes the red edge of the bin, so the next bins use the binned opacity
        pkt.next_trans = -1;
        tau_bin = tau_lines + (chi_cont * binedgedist);
      } else if (tau_bin > tau_rnd - tau) {
        const auto edist = std::max(dist + ((tau_rnd - tau) / chi_tot), 0.);
        // strict comparison, so that a draw of exactly zero cannot select the bound-bound channel
        // when its opacity is zero (rng_uniform() rejects one but can return zero). Otherwise a
        // wavelength bin with no line opacity could take the thermalisation branch, and in a cell
        // with no line opacity at all the Planck sampling that follows has nothing to sample from.
        const bool event_is_boundbound = rng_uniform(get_rngstate(pkt)) < chi_bb_expansionopac / chi_tot;
        return {edist, event_is_boundbound};
      }
    } else if (chi_bb_expansionopac == 0.) {
      // This also covers a packet that starts below the first wavelength bin.
      if (chi_cont > 0. && chi_cont * distance_in_bin >= tau_rnd - tau) {
        return {dist + ((tau_rnd - tau) / chi_cont), false};
      }
    } else if (tau_bin >= tau_rnd - tau || distance_in_bin < binedgedist ||
               (binindex == binindex_start && nu_cmf < get_expopac_bin_nu_upper(binindex))) {
      // A partial bin can contain lines that the packet cannot reach. Trace only the part of the bin on the path.
      auto pkt_bin_start = pkt;
      pkt_bin_start.nu_cmf = nu_cmf;
      // The retrace runs at the time of the packet, the same as the bin walk above. The bin opacity holds the
      // Sobolev optical depths at t_mid over a path length of c t_mid. The bin walk multiplies it by the path
      // length at the packet time, so the bin optical depth scales with t / t_mid. The line-by-line Sobolev
      // optical depths scale in the same way with the packet time. A retrace at t_mid would instead give each
      // line distance a scale of t_mid / t.
      pkt_bin_start.prop_time = prop_time;
      pkt_bin_start.next_trans =
          first_line_in_bin(globals::linelist.nu, binindex, pkt.nu_cmf, pkt.next_trans, nu_cmf_abort);
      const auto [edist_in_bin, next_trans_after_bin, event_is_boundbound, tau_lines] =
          get_possible_event(nonemptymgi, pkt_bin_start, chi_rpkt_cont, mastate, tau_rnd - tau, distance_in_bin,
                             std::max(next_bin_edge_nu, nu_cmf_abort), dnu_on_dl, doppler, globals::linelist);
      if (!(edist_in_bin > distance_in_bin)) {
        return {dist + edist_in_bin, event_is_boundbound};
      }
      // Continue with the same optical depth target. Only the lines that the packet passed contribute.
      tau_bin = tau_lines + (chi_cont * distance_in_bin);
    }
    if (!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value() && distance_in_bin < binedgedist) {
      return {std::numeric_limits<double>::max(), false};
    }

    tau += tau_bin;
    dist += binedgedist;

    if constexpr (!USE_RELATIVISTIC_DOPPLER_SHIFT) {
      move_pkt_withtime(pos, pkt.dir, prop_time, nu_rf, nu_cmf, e_rf, e_cmf, binedgedist);
    } else {
      // avoid move_pkt_withtime() to skip the standard Doppler shift calculation
      // and use the linear approx instead
      prop_time += binedgedist / CLIGHT_PROP;
      nu_cmf = pkt.nu_cmf + (dnu_on_dl * dist);  // equals next_bin_edge_nu up to rounding
      assert_testmodeonly(nu_cmf <= pkt.nu_cmf);
    }

    if (nu_cmf <= nu_cmf_abort) {
      // hit edge of cell or timestep limit
      return {std::numeric_limits<double>::max(), false};
    }
  }

  // no more binned opacity bins (the packet is redshifting past the red end of the wavelength
  // grid), but the continuum processes (electron scattering, bound-free, free-free) still provide
  // opacity, so sample the remaining optical depth against them (cf. the vpkt tracer, which adds
  // the continuum opacity independently of the binned opacity range)
  const double chi_cont = chi_rpkt_cont.total() * doppler;
  if (chi_cont > 0.) {
    return {dist + ((tau_rnd - tau) / chi_cont), false};
  }
  return {std::numeric_limits<double>::max(), false};
}

namespace {

// Give an r-packet a new direction that is isotropic in the comoving frame, and set its rest-frame frequency and
// energy. The packet is then unpolarised.
DEVICE_FUNC void set_isotropic_cmf_direction(Packet& pkt) {
  const auto dir_cmf = get_rand_isotropic_unitvec(get_rngstate(pkt));

  // This direction is in the cmf - we want to convert it to the rest
  // frame - use aberration of angles. We want to convert from cmf to
  // rest so need -ve velocity.
  const auto vel_vec = get_velocity(pkt.pos, -pkt.prop_time);
  // negative time since we want the backwards transformation here

  pkt.dir = angle_ab(dir_cmf, vel_vec);

  set_pkt_restframe_from_cmf(pkt);

  if constexpr (POL_ON) {
    // Reset to unpolarised
    pkt.stokes_u = 0.;
    pkt.stokes_q = 0.;
  }
}

// Scatter an r-packet in a direction that is isotropic in the comoving frame, at the same comoving frequency and
// energy. A scattering keeps emissiontype (see emit_rpkt()), but it sets the position and the time of the last
// emission.
DEVICE_FUNC void isotropic_scatter_rpkt(Packet& pkt) {
  assert_testmodeonly(pkt.type == TYPE_RPKT);
  set_isotropic_cmf_direction(pkt);
  pkt.em_pos = pkt.pos;
  pkt.em_time = static_cast<float>(pkt.prop_time);
}

// Scatter an r-packet off a free electron: sample the new direction in the comoving frame and transform
// it back to the rest frame, also updating the Stokes parameters when POL_ON. The scattering is
// coherent, so the comoving-frame frequency and energy are unchanged.
void electron_scatter_rpkt(Packet& pkt) {
  // now make the packet a r-pkt and set further flags
  pkt.type = TYPE_RPKT;

  const auto vel_vec = get_velocity(pkt.pos, pkt.prop_time);

  // Transform Stokes Parameters from the RF to the CMF

  const auto [old_dir_cmf, q_i_cmf, u_i_cmf] = (POL_ON ? frame_transform(pkt.dir, pkt.stokes_q, pkt.stokes_u, vel_vec)
                                                       : std::make_tuple(angle_ab(pkt.dir, vel_vec), 0., 0.));

  // Outcoming direction. Compute the new cmf direction from the old direction and the scattering angles (see
  // Kalos & Whitlock 2008, Monte Carlo Methods, 2nd ed., Wiley-VCH, doi:10.1002/9783527626212)
  double M = 0.;
  double phisc = 0.;

  if constexpr (DIPOLE) {
    // Assume dipole function: sample the scattering direction cosine M and azimuth angle phisc by
    // rejection (see Code & Whitney 1995, ApJ, 441, 400-407, doi:10.1086/175363). p is the phase function value for
    // the trial angles and x is a uniform draw from (0, 2) (an upper bound on p); the trial is accepted when x <= p.
    double p = 0.;
    double x = 1.;
    while (x > p) {
      M = (2. * rng_uniform_pos(get_rngstate(pkt))) - 1.;
      const double musquared = pow2(M);
      phisc = 2 * PI * rng_uniform(get_rngstate(pkt));

      // NB: the rotational matrix R here is chosen in the clockwise direction ("+").
      // In Bulla, Sim & Kromer (2015), MNRAS, 450, 967-981, doi:10.1093/mnras/stv657, equations (10) and (12)
      // refer to the specific case shown in Fig.2 where the angle i2
      // is measured in the counter-clockwise direction. Therefore we use the clockwise rotation matrix but
      // with -i1. Here, instead, we calculate the angle in the clockwise direction from 0 to 2PI.
      // For instance, the i1 angle in Fig.2 of Bulla et al. (2015) corresponds to 2PI-i1 here.
      // NB2: the i1 and i2 angles computed in the code (before and after scattering) are instead as in Bulla et al.
      // (2015)
      p = (musquared + 1) + ((musquared - 1) * ((cos(2 * phisc) * q_i_cmf) + (sin(2 * phisc) * u_i_cmf)));

      // x is in (0, 2), so the loop also rejects a direction with p <= 0
      x = 2. * rng_uniform_pos(get_rngstate(pkt));
    }
  } else {
    // Assume isotropic scattering
    M = (2. * rng_uniform(get_rngstate(pkt))) - 1.;
    phisc = 2 * PI * rng_uniform(get_rngstate(pkt));
  }

  const double cos_tsc = M;  // M is cos(tsc) by construction
  const double sin_tsc = std::sqrt(1. - pow2(M));

  // phisc starts at the meridian axis ref1 of the Stokes parameters
  const auto [ref1, ref2] = meridian(old_dir_cmf);
  const double cos_phisc = cos(phisc);
  const double sin_phisc = sin(phisc);
  const auto new_dir_cmf = Vec3d{
      (cos_tsc * old_dir_cmf[0]) + (sin_tsc * ((cos_phisc * ref1[0]) - (sin_phisc * ref2[0]))),
      (cos_tsc * old_dir_cmf[1]) + (sin_tsc * ((cos_phisc * ref1[1]) - (sin_phisc * ref2[1]))),
      (cos_tsc * old_dir_cmf[2]) + (sin_tsc * ((cos_phisc * ref1[2]) - (sin_phisc * ref2[2]))),
  };

  if constexpr (POL_ON) {
    // Need to rotate Stokes Parameters in the scattering plane
    std::tie(pkt.dir, pkt.stokes_q, pkt.stokes_u, std::ignore) =
        scatter_polarisation_to_rf(old_dir_cmf, new_dir_cmf, q_i_cmf, u_i_cmf, vel_vec);
  } else {
    pkt.dir = angle_ab(new_dir_cmf, Vec3d{-vel_vec[0], -vel_vec[1], -vel_vec[2]});
  }

  // Check unit vector
  assert_testmodeonly(fabs(vec_len(pkt.dir) - 1.) < 1.e-6);

  set_pkt_restframe_from_cmf(pkt);

  // a scattering keeps emissiontype (see emit_rpkt()), but it sets the position and the time of the last emission
  pkt.em_pos = pkt.pos;
  pkt.em_time = static_cast<float>(pkt.prop_time);
}

template <bool USECELLHISTANDUPDATEPHIXSLIST, bool SELECTCONTINUUM = false, bool WEIGHT_BY_HEATING_FRACTION = false>
auto calculate_chi_bf_gammacontr(int nonemptymgi, double nu, Phixslist& phixslist,
                                 double chi_bf_sum_selectionthreshold = 0.)
    -> std::conditional_t<SELECTCONTINUUM, int, double>;

// Handle a continuum interaction of an r-packet by sampling which continuum process occurs, in
// proportion to its share of the total continuum opacity: electron scattering (coherent in the comoving
// frame; see electron_scatter_rpkt()), free-free absorption (packet becomes a k-packet), or bound-free absorption
// (packet activates a macro-atom in the upper ion with probability nu_edge / nu, the ionisation energy fraction,
// and otherwise becomes a k-packet carrying the freed electron's kinetic energy). Here nu is the frequency of the
// packet at the absorption, and the probability is at most one.
void rpkt_event_continuum(Packet& pkt, ContinuumOpacity& chi_rpkt_cont) {
  // the Doppler factor of the comoving-frame opacity is the same for every process, so the branch probabilities
  // do not need it
  const double chi_cont = chi_rpkt_cont.total();
  const double chi_escatter = chi_rpkt_cont.chi_escatter;
  const double chi_ff = chi_rpkt_cont.chi_freefree_heat;
  const double chi_bf = chi_rpkt_cont.chi_boundfree;

  const auto chi_rnd = rng_uniform(get_rngstate(pkt)) * chi_cont;
  if (chi_rnd < chi_escatter) {
    // electron scattering occurs
    // in this case the packet stays a R_PKT of same nu_cmf as before (coherent scattering) but with different direction
    pkt.nscatterings++;
    stats::increment(stats::Counter::ELECTRON_SCATTERINGS);

    // generate a virtual packet
    if constexpr (VPKT_ON) {
      vpkt::trace_vpkts(pkt, TYPE_RPKT);
    }

    electron_scatter_rpkt(pkt);

  } else if (chi_rnd < chi_escatter + chi_ff) {
    // ff: transform to k-pkt
    stats::increment(stats::Counter::K_STAT_FROM_FF);
    pkt.type = TYPE_KPKT;
    pkt.absorptiontype = ABSTYPE_FREEFREE;
    pkt.absorptionfreq = pkt.nu_rf;
  } else if (chi_rnd < chi_escatter + chi_ff + chi_bf) {
    // bf: transform to k-pkt or activate macroatom corresponding to probabilities

    pkt.absorptiontype = ABSTYPE_BOUNDFREE;
    pkt.absorptionfreq = pkt.nu_rf;

    // Determine in which continuum the bf-absorption occurs: the first continuum for which the
    // cumulative opacity exceeds a random fraction of the total (or the last one if none does).
    // The cumulative sum is not recorded during opacity evaluations (it is only needed here, and
    // continuum events are far rarer than evaluations), so redo the summation, stopping at the
    // selected continuum. Evaluating at the frequency of the last opacity calculation (not the
    // packet's current frequency, which may have drifted within the recalculation tolerance)
    // reproduces the running sum that chi_boundfree was accumulated from.
    const double chi_bf_rand = rng_uniform(get_rngstate(pkt)) * chi_rpkt_cont.chi_boundfree;

    const int allcontindex = calculate_chi_bf_gammacontr<true, true>(chi_rpkt_cont.nonemptymgi, chi_rpkt_cont.nu,
                                                                     chi_rpkt_cont.phixslist, chi_bf_rand);

    const double nu_edge = globals::allcont.nu_edge[allcontindex];
    const int element = globals::allcont.element[allcontindex];
    const int ion = globals::allcont.ion[allcontindex];
    const int level = globals::allcont.level[allcontindex];
    const int phixstargetindex = globals::allcont.phixstargetindex[allcontindex];

    // decide whether we go to ionisation energy or to the thermal pool. The ionisation energy fraction belongs
    // to the photon that the continuum absorbs, so the split uses the frequency of the packet at the absorption.
    // The bound-free heating estimator in update_estimators() uses the same frequency. The selection above admits
    // only continua with nu_edge <= chi_rpkt_cont.nu. The packet has a lower frequency after the move, and that
    // frequency can lie below the edge of the selected continuum. The ratio then exceeds one, and the whole energy
    // goes to the ionisation, which is the limit of a photon at the edge.
    assert_testmodeonly(nu_edge <= chi_rpkt_cont.nu);
    if (rng_uniform(get_rngstate(pkt)) < std::min(1., nu_edge / pkt.nu_cmf)) {
      stats::increment(stats::Counter::MA_STAT_ACTIVATION_BF);

      do_macroatom(pkt, {
                            .element = element,
                            .ion = ion + 1,
                            .level = get_phixsupperlevel(element, ion, level, phixstargetindex),
                            .activatingline = -99,
                        });
    } else {
      // transform to k-pkt
      stats::increment(stats::Counter::K_STAT_FROM_BF);
      pkt.type = TYPE_KPKT;
    }
  } else {
    assert_always(false);
  }
}

// Add the path contribution to the radiation field, free-free heating, photoionisation, and bound-free heating
// estimators of the cell. The move functions do not do this, because some moved packets do not contribute.
void update_estimators(const Packet& pkt, const double distance, const int nonemptymgi,
                       const ContinuumOpacity& chi_rpkt_cont, const bool thickcell) {
  // Update only non-empty cells
  assert_testmodeonly(nonemptymgi >= 0);
  const double nu_cmf = pkt.nu_cmf;
  double distance_e_cmf = distance * pkt.e_cmf;
  if constexpr (RPKT_ESTIMATORS_USE_COMOVING_PATH_LENGTH) {
    // The Doppler factor converts the path length from the rest frame to the comoving frame, as in equation 152 of
    // Noebauer & Sim (2019), Living Reviews in Computational Astrophysics, 5, 1, doi:10.1007/s41115-019-0004-9.
    distance_e_cmf *= calculate_doppler_nucmf_on_nurf(pkt.pos, pkt.dir, pkt.prop_time);
  }

  radfield::update_estimators(nonemptymgi, distance_e_cmf, nu_cmf, chi_rpkt_cont.phixslist, thickcell);

  if (thickcell) {
    // chi_rpkt_cont and phixslist are not known for thick cells
    return;
  }

  // ffheatingestimator does not depend on ion and element, so an array with gridsize is enough.
  atomicadd(globals::ffheatingestimator[nonemptymgi], distance_e_cmf * chi_rpkt_cont.chi_freefree_heat);

  if constexpr (USE_LUT_PHOTOION || USE_ION_BFHEATING_ESTIMATORS) {
    for (int i = 0; i < globals::nbfcontinua_ground; i++) {
      const double nu_edge = globals::groundcont_nu_edge[i];
      if (nu_cmf <= nu_edge) {
        // because groundcont is sorted by nu_edge ascending, nu_cmf < nu_edge for all remaining items
        return;
      }
      const ptrdiff_t ionestimindex = (static_cast<ptrdiff_t>(nonemptymgi) * globals::nbfcontinua_ground) + i;

      if constexpr (USE_LUT_PHOTOION) {
        atomicadd(globals::gammaestimator[ionestimindex],
                  chi_rpkt_cont.phixslist.groundcont_gamma_contr[i] * (distance_e_cmf / nu_cmf));
      }

      if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
        atomicadd(globals::bfheatingestimator[ionestimindex],
                  chi_rpkt_cont.phixslist.groundcont_gamma_contr[i] * distance_e_cmf * (1. - (nu_edge / nu_cmf)));
      }
    }
  }
}

// Update an r-packet and return true if no mgi change (or it goes into an empty cell) and no pkttype change and not
// reached end of timestep, otherwise false
auto do_rpkt_step(Packet& pkt, const double t2, ContinuumOpacity& chi_rpkt_cont) -> bool {
  const auto nonemptymgi = grid::get_propcell_nonemptymgi(pkt.cellindex);

  MacroAtomState pktmastate{};

  // draw random optical depth to next physical event
  const double tau_rnd = -std::log(static_cast<double>(rng_uniform_pos(get_rngstate(pkt))));

  // boundarydist is the distance to the boundary of the propagation cell, and next_cellindex is the cell behind it
  const auto [boundarydist, next_cellindex] = grid::boundary_distance(pkt.dir, pkt.pos, pkt.prop_time, pkt.cellindex);

  if (boundarydist == 0) {
    grid::change_cell_or_escape(pkt, next_cellindex);
    const int new_nonemptymgi = grid::get_propcell_nonemptymgi(pkt.cellindex);

    return (pkt.type == TYPE_RPKT && (new_nonemptymgi < 0 || new_nonemptymgi == nonemptymgi));
  }

  // maximum travel distance before t2 (end of timestep) is tdist
  const double tdist = (t2 - pkt.prop_time) * CLIGHT_PROP;

  assert_always(tdist >= 0);

  const double abort_dist = std::min(tdist, boundarydist);

  // Get distance to the next physical event (continuum or bound-bound)
  double edist = -1;
  bool event_is_boundbound = true;
  const bool thickcell = (nonemptymgi >= 0) && (grid::thick_allcells[nonemptymgi] == grid::CellThickness::THICK);
  if (nonemptymgi < 0) {
    // for empty cells no physical event occurs. The packets just propagate.
    edist = std::numeric_limits<double>::max();
    if constexpr (!(RPKT_USE_BINNED_OPACITIES && THERMAL_EMISSION_AT_LINE_FREQUENCIES)) {
      pkt.next_trans = -1;  // skip over lines and search for line list position on the next non-empty cell
    }
  } else if (thickcell) {
    // In the case of optically thick cells, we treat the packets in grey approximation to speed up the calculation

    const double chi_grey = grid::kappagrey_allcells[nonemptymgi] * grid::get_rho(nonemptymgi) *
                            calculate_doppler_nucmf_on_nurf(pkt.pos, pkt.dir, pkt.prop_time);

    edist = tau_rnd / chi_grey;
    if constexpr (!(RPKT_USE_BINNED_OPACITIES && THERMAL_EMISSION_AT_LINE_FREQUENCIES)) {
      // with the line emission in binned transport, the bin walk keeps the line position while the packet is in the
      // bin of the line that emitted it, and it resets the position when the packet is past that bin
      pkt.next_trans = -1;
    }
  } else {
    calculate_chi_rpkt_cont<true>(pkt.nu_cmf, chi_rpkt_cont, nonemptymgi);

    // for USE_RELATIVISTIC_DOPPLER_SHIFT, we will use a linear approximation for
    // the frequency change from start to abort (cell boundary/timestep end)

    const auto nu_cmf_abort = get_nu_cmf_abort(pkt.pos, pkt.dir, pkt.prop_time, pkt.nu_rf, abort_dist);
    const auto dnu_on_dl = (nu_cmf_abort - pkt.nu_cmf) / abort_dist;
    const auto doppler = calculate_doppler_nucmf_on_nurf(pkt.pos, pkt.dir, pkt.prop_time);

    // The comoving frequency decreases strictly along the path. A gradient that is not negative and finite
    // comes from rounding, when abort_dist is zero or too short to change the frequency. Such a gradient
    // makes each event distance infinite or NaN, so the packet moves to the abort distance with no event.
    if (!std::isfinite(dnu_on_dl) || (dnu_on_dl >= 0.)) [[unlikely]] {
      edist = std::numeric_limits<double>::max();
    } else if constexpr (RPKT_USE_BINNED_OPACITIES) {
      std::tie(edist, event_is_boundbound) = get_possible_event_expansion_opacity(
          nonemptymgi, pkt, chi_rpkt_cont, pktmastate, tau_rnd, abort_dist, nu_cmf_abort, dnu_on_dl, doppler);
      if constexpr (!THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
        // the bin walk passes lines without a line position, so the next step searches from nu_cmf. With
        // THERMAL_EMISSION_AT_LINE_FREQUENCIES, the bin walk sets the line position itself.
        pkt.next_trans = -1;
      }
    } else {
      std::tie(edist, pkt.next_trans, event_is_boundbound, std::ignore) =
          get_possible_event(nonemptymgi, pkt, chi_rpkt_cont, pktmastate, tau_rnd, abort_dist, nu_cmf_abort, dnu_on_dl,
                             doppler, globals::linelist);
    }
  }
  assert_always(edist >= 0);

  // move to the nearest of the three events, and update the estimators at the midpoint of the path
  const double distance = std::min(abort_dist, edist);
  move_pkt_withtime(pkt, distance / 2.);
  if (nonemptymgi >= 0) {
    update_estimators(pkt, distance, nonemptymgi, chi_rpkt_cont, thickcell);
  }
  move_pkt_withtime(pkt, distance / 2.);

  if ((edist < boundarydist) && (edist <= tdist)) [[likely]] {
    // bound-bound or continuum event occurs before cell crossing or end of timestep
    // The previously selected event occurs
    stats::increment(stats::Counter::INTERACTIONS);
    if (thickcell) {
      pkt.nscatterings++;
      stats::increment(stats::Counter::ELECTRON_SCATTERINGS);

      // the code treats the grey event as a coherent scattering, so the event keeps the emission type
      isotropic_scatter_rpkt(pkt);
    } else if (!event_is_boundbound) {
      rpkt_event_continuum(pkt, chi_rpkt_cont);
    } else if constexpr (!RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()) {
      stats::increment(stats::Counter::MA_STAT_ACTIVATION_BB);

      pkt.absorptiontype = pktmastate.activatingline;
      pkt.absorptionfreq = pkt.nu_rf;

      do_macroatom(pkt, pktmastate);
    } else {
      // With binned opacities, the event comes from a bin and pktmastate holds no activating line, so the absorption
      // type gets the sentinel for a binned absorption. The line-by-line walk of the bin of the line that emitted the
      // packet (see THERMAL_EMISSION_AT_LINE_FREQUENCIES) sets the line position after the line of the event.
      pkt.absorptiontype = (RPKT_USE_BINNED_OPACITIES && pkt.next_trans < 0) ? ABSTYPE_BOUNDBOUND_EXPANSIONOPACITY
                                                                             : pktmastate.activatingline;
      pkt.absorptionfreq = pkt.nu_rf;

      // Probability based thermalisation (i.e. redistribution of the packet frequency) or scattering
      const bool thermalise = RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() >= 1. ||
                              rng_uniform(get_rngstate(pkt)) < RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value();
      if (thermalise) {
        // the packet passes through the thermal pool, so it gets the radiative share of the cell as a k-packet does
        pkt.e_cmf *= kpkt::get_radiative_energy_factor(nonemptymgi);
        // Thermal redistribution of frequency
        const auto [nu_cmf_thermal, emitting_lineindex] = sample_thermal_emission(nonemptymgi, get_rngstate(pkt));
        pkt.nu_cmf = nu_cmf_thermal;
        // after an emission by a line, the packet starts after that line, so that it cannot interact with it
        pkt.next_trans = (emitting_lineindex >= 0) ? emitting_lineindex + 1 : -1;
        // a thermal re-emission at a new frequency, so the packet no longer traces back to the previous emission
        reset_last_thermal_emission(pkt);

        // re-emit rather than scatter, so that this event is not counted as an electron scattering
        pkt.nscatterings = 0;

        emit_rpkt(pkt, (emitting_lineindex >= 0) ? emitting_lineindex : EMTYPE_NOTSET);
        if (emitting_lineindex >= 0) {
          // the true emission record points to this line emission, as after a k-packet emission
          pkt.trueemissiontype = emitting_lineindex;
          pkt.trueem_pos = pkt.em_pos;
          pkt.trueem_time = pkt.em_time;
        }
      } else {
        // pure line scattering, so the packet keeps its comoving frequency in a new direction. nscatterings stays
        // unchanged, because this event is not an electron scattering.
        stats::increment(stats::Counter::RESONANCESCATTERINGS);
        isotropic_scatter_rpkt(pkt);
      }

      // the thermal re-emission and the line scattering are isotropic in the comoving frame, not a dipole
      if constexpr (VPKT_ON) {
        vpkt::trace_vpkts(pkt, thermalise ? TYPE_KPKT : TYPE_MA);
      }
    }

    return (pkt.type == TYPE_RPKT);
  }

  if ((boundarydist <= tdist) && (boundarydist <= edist)) {
    // cell crossing event occurs before interaction or end of timestep
    if (next_cellindex != pkt.cellindex) {
      grid::change_cell_or_escape(pkt, next_cellindex);
      if (next_cellindex < 0) {
        // we left the grid, so we can stop tracking this packet
        return false;
      }
      const auto new_nonemptymgi = grid::get_propcell_nonemptymgi(pkt.cellindex);
      // if the new cell is empty or the same as the previous one, keep going, otherwise we'll need to change the cell
      // cache
      return ((new_nonemptymgi < 0) || (new_nonemptymgi == nonemptymgi));
    }
    return true;  // if next_cellindex == pkt.cellindex, we reached the maximum path length and are not changing cell
  }

  if ((tdist < boundarydist) && (tdist <= edist)) [[unlikely]] {
    // reaches end of timestep before cell boundary or interaction
    pkt.prop_time = t2;

    return false;
  }

  fatal_crash("do_rpkt_step: no event selected: edist {} boundarydist {} tdist {}", edist, boundarydist, tdist);
}

// calculate the free-free absorption (to kpkt heating) coefficient [cm^-1]
// = kappa(free-free) * nne
auto calculate_chi_ffheating(const int nonemptymgi, const double nu, const bool use_cellcache) -> double {
  const auto clumpednne = grid::get_nne(nonemptymgi) * grid::get_clumpfactor(nonemptymgi);
  const auto T_e = grid::Te_allcells[nonemptymgi];
  assert_testmodeonly(!use_cellcache || get_cellcache(nonemptymgi).nonemptymgi == nonemptymgi);
  const auto chi_ff_nnionpart =
      use_cellcache ? get_cellcache(nonemptymgi).chi_ff_nnionpart[0] : calculate_chi_ffheat_nnionpart(nonemptymgi);

  const double chi_ff = chi_ff_nnionpart / pow3(nu) * clumpednne * (1 - exp(-HOVERKB * nu / T_e));

  assert_testmodeonly(std::isfinite(chi_ff));
  assert_testmodeonly(chi_ff >= 0);

  return chi_ff;
}

// sum the bound-free opacity at frequency nu over all photoionisation continua (using the
// binary-searched frequency window of contributing edges), returning the total. When
// USECELLHISTANDUPDATEPHIXSLIST is true, also record each continuum's estimator contribution in
// the phixslist. With SELECTCONTINUUM instead return the index of the continuum at which the
// running opacity sum first exceeds chi_bf_sum_selectionthreshold (or the last continuum in the
// window if it never does): rpkt_event_continuum() uses this to sample which continuum absorbs,
// redoing the same summation as the opacity evaluation and stopping at the selected continuum.
// In that mode nothing is written to the phixslist, so the estimator contributions keep the
// values of the original evaluation. With WEIGHT_BY_HEATING_FRACTION, each continuum has the weight
// 1 - nu_edge / nu, which is the fraction of the absorbed energy that goes to the thermal pool.
template <bool USECELLHISTANDUPDATEPHIXSLIST, bool SELECTCONTINUUM, bool WEIGHT_BY_HEATING_FRACTION>
auto calculate_chi_bf_gammacontr(const int nonemptymgi, const double nu, Phixslist& phixslist,
                                 const double chi_bf_sum_selectionthreshold)
    -> std::conditional_t<SELECTCONTINUUM, int, double> {
  static_assert(!SELECTCONTINUUM || !WEIGHT_BY_HEATING_FRACTION);
  double chi_bf_sum = 0.;
  if constexpr (USECELLHISTANDUPDATEPHIXSLIST && !SELECTCONTINUUM &&
                (USE_LUT_PHOTOION || USE_ION_BFHEATING_ESTIMATORS)) {
    std::ranges::fill(phixslist.groundcont_gamma_contr, 0.);
  }

  const auto T_e = grid::Te_allcells[nonemptymgi];
  const auto clumpednne = grid::get_nne(nonemptymgi) * grid::get_clumpfactor(nonemptymgi);
  // only the no-cellcache instantiation applies keep_this_cont per continuum; the cellcache path reads
  // the stored result from allcont_keepbits, so it never needs this
  const auto nnetot = USECELLHISTANDUPDATEPHIXSLIST ? 0.F : grid::get_nnetot(nonemptymgi);
  const auto& allcont_nu_edge = globals::allcont.nu_edge;

  const double modified_sahafact_statweightpart = SAHACONST * std::pow(T_e, -1.5);
  // the stimulated correction factor exp(-H (nu - nu_edge) / (KB T_e)) factorises into this per-call
  // part times a cached per-continuum part (see allcont_stimfactor_edgepart in globals.h)
  const double exp_minus_hnu_over_kte = std::exp(-HOVERKB * nu / T_e);
  // if the per-call factor is subnormal (flushed to zero under fast-math) or zero, multiplying it by a
  // large finite cached edge part could wrongly zero a stimulated correction of order unity, so the
  // factorisation is unusable and every continuum takes the direct path for this call
  const bool stimfactor_split_usable = (exp_minus_hnu_over_kte >= std::numeric_limits<double>::min());
  // above this exponent the cached edge part would overflow, so such continua stay uncached and keep
  // computing the factor directly
  constexpr double stimfactor_edgepart_maxexponent = 690.;

  // allcont is sorted by nu_edge in ascending order, so the continua with nu_edge > nu end the window
  const int allcontend = static_cast<int>(std::ranges::upper_bound(allcont_nu_edge, nu) - allcont_nu_edge.begin());

  // require that nu <= nu_edge * last_phixs_nuovernuedge, which can exclude some low-nu edges
  const auto allcontbegin =
      static_cast<int>(std::ranges::lower_bound(allcont_nu_edge.first(allcontend), nu / last_phixs_nuovernuedge) -
                       allcont_nu_edge.begin());

  assert_testmodeonly(allcontbegin >= 0);
  assert_testmodeonly(allcontend <= globals::nbfcontinua);
  assert_testmodeonly(allcontbegin <= allcontend);

  if constexpr (USECELLHISTANDUPDATEPHIXSLIST && !SELECTCONTINUUM) {
    phixslist.bfestimend =
        static_cast<int>(std::ranges::upper_bound(globals::bfestim_nu_edge, nu) - globals::bfestim_nu_edge.begin());

    phixslist.bfestimbegin = static_cast<int>(
        std::ranges::lower_bound(globals::bfestim_nu_edge.first(phixslist.bfestimend), nu / last_phixs_nuovernuedge) -
        globals::bfestim_nu_edge.begin());

    if constexpr (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
      // only the contributing continua write below, so clear the rest of the window here. This window
      // holds exactly the continua of [allcontbegin, allcontend) that have an estimator index.
      std::ranges::fill(
          phixslist.gamma_contr.subspan(phixslist.bfestimbegin, phixslist.bfestimend - phixslist.bfestimbegin), 0.);
    }
  }

  // const ref these so that the compiler knows they don't change in the loop (and shortens the names)
  const auto& allcont_element = globals::allcont.element;
  const auto& allcont_ion = globals::allcont.ion;
  const auto& allcont_level = globals::allcont.level;
  const auto& allcont_bfestimindex = globals::allcont.bfestimindex;
  const auto& allcont_upperlevel = globals::allcont.upperlevel;
  const auto& allcont_uniquelevelindex = globals::allcont.uniquelevelindex;
  const auto& allcont_groundcontestimindex = globals::allcont.groundcontestimindex;
  const auto& allcont_probability = globals::allcont.probability;
  // a local copy, because the loop below stores double values
  const double nphixsnuincrement = globals::NPHIXSNUINCREMENT;

  // Only the cellcache instantiation reads the slot: in single-slot mode get_cellcache() returns the
  // calling rank's one shared slot, which generally holds a different cell.
  const auto& cacheslot = get_cellcache(nonemptymgi);
  assert_testmodeonly(!USECELLHISTANDUPDATEPHIXSLIST || cacheslot.nonemptymgi == nonemptymgi);

  // the last continuum that contributed to the sum, for the roundoff fallback below
  // NOLINTNEXTLINE(misc-const-correctness): written only in the SELECTCONTINUUM instantiation
  [[maybe_unused]] int lastcontindex = -1;

  // Walk the window a word of the keep bitmap at a time, visiting only the continua whose bit is set and
  // holding the rest of the word in a register meanwhile. The no-cellcache instantiation has no bitmap, so
  // it walks an all-ones word and applies keep_this_cont() per continuum instead.
  for (int word = allcontbegin / keepbits_wordbits; word * keepbits_wordbits < allcontend; word++) {
    auto bits = USECELLHISTANDUPDATEPHIXSLIST ? cacheslot.allcont_keepbits[word] : ~UINT64_C(0);

    // drop the bits of the first and last words that fall outside [allcontbegin, allcontend)
    if (word == (allcontbegin / keepbits_wordbits)) {
      bits &= ~UINT64_C(0) << static_cast<unsigned>(allcontbegin % keepbits_wordbits);
    }
    if (((word + 1) * keepbits_wordbits) > allcontend) {
      bits &= ~UINT64_C(0) >> static_cast<unsigned>(keepbits_wordbits - (allcontend % keepbits_wordbits));
    }

    while (bits != 0) {
      const int i = (word * keepbits_wordbits) + lowest_set_bit(bits);
      bits &= bits - 1;  // clear the lowest set bit

      double nnlevel{};
      if constexpr (USECELLHISTANDUPDATEPHIXSLIST) {
        nnlevel = cacheslot.allcont_nnlevel[i];
      } else {
        const int element = allcont_element[i];
        const int ion = allcont_ion[i];
        const int level = allcont_level[i];
        if (!keep_this_cont(element, ion, level, nonemptymgi, nnetot)) {
          continue;
        }
        nnlevel = calculate_levelpop(nonemptymgi, element, ion, level);
        if (!(nnlevel > 0)) {
          continue;
        }
      }

      const double nu_edge = allcont_nu_edge[i];
      const double sigma_bf = photoionisation_crosssection_fromtable(get_phixs_table(allcont_uniquelevelindex[i]),
                                                                     nu_edge, nu, nphixsnuincrement);

      // negative means "not computed for this cell yet", which is what cellcacheslot_populate() fills the
      // cache with, and is also what the no-cellcache instantiation always sees (it has no cache entry
      // belonging to this cell to read).
      // These lazy caches may be filled by concurrent workers of the same cell: every writer stores
      // identical values and a stale read of a sentinel just repeats the computation, with the relaxed
      // atomic accesses (plain loads and stores in a serial build) making that well-defined. Each cached
      // value must also be usable on its own, so the slow path below never infers the validity of one
      // cached entry from the other.
      const double stimfactor_edgepart =
          USECELLHISTANDUPDATEPHIXSLIST ? atomicload(cacheslot.allcont_stimfactor_edgepart[i]) : -1.;

      double stimfactor{};
      if (stimfactor_edgepart >= 0. && stimfactor_split_usable) [[likely]] {
        stimfactor = stimfactor_edgepart * exp_minus_hnu_over_kte;
      } else {
        // the edge part is not cached, so compute the stimulated correction factor directly from
        // nu - nu_edge
        const int element = allcont_element[i];
        const int ion = allcont_ion[i];
        const int level = allcont_level[i];

        double modified_departure_ratio = -1.;
        if constexpr (USECELLHISTANDUPDATEPHIXSLIST) {
          modified_departure_ratio = atomicload(cacheslot.allcont_modified_departureratios[i]);
        }
        if (modified_departure_ratio < 0) {
          const int upper = allcont_upperlevel[i];
          const double nnupperionlevel = USECELLHISTANDUPDATEPHIXSLIST
                                             ? get_cellcache_levelpop(nonemptymgi, element, ion + 1, upper)
                                             : calculate_levelpop(nonemptymgi, element, ion + 1, upper);
          const double modified_sahafact = modified_sahafact_statweightpart * stat_weight(element, ion, level) /
                                           stat_weight(element, ion + 1, upper);
          modified_departure_ratio = nnupperionlevel / nnlevel * clumpednne * modified_sahafact;
          if constexpr (USECELLHISTANDUPDATEPHIXSLIST) {
            atomicstore(cacheslot.allcont_modified_departureratios[i], modified_departure_ratio);
          }
        }

        stimfactor = modified_departure_ratio * exp(-HOVERKB * (nu - nu_edge) / T_e);

        if constexpr (USECELLHISTANDUPDATEPHIXSLIST) {
          // cache the edge part for subsequent evaluations of this continuum in this cell.
          // The complete cached product must be finite: for a large enough departure ratio the product
          // can overflow even when the edge exponential alone does not, and recombining an infinity with
          // the per-call factor would wrongly zero the continuum's opacity contribution. Continua whose
          // product is not representable are simply never cached and keep taking this direct path.
          const double edge_exponent = HOVERKB * nu_edge / T_e;
          if (edge_exponent < stimfactor_edgepart_maxexponent) {
            const double edgepart = modified_departure_ratio * std::exp(edge_exponent);
            if (std::isfinite(edgepart)) {
              atomicstore(cacheslot.allcont_stimfactor_edgepart[i], edgepart);
            }
          }
        }
      }
      // photoionisation minus stimulated recombination
      const double corrfactor = std::max(0., 1 - stimfactor);

      const double sigma_contr = sigma_bf * allcont_probability[i] * corrfactor;

      if constexpr (USECELLHISTANDUPDATEPHIXSLIST && !SELECTCONTINUUM &&
                    (USE_LUT_PHOTOION || USE_ION_BFHEATING_ESTIMATORS)) {
        if (allcont_groundcontestimindex[i] >= 0) {
          phixslist.groundcont_gamma_contr[allcont_groundcontestimindex[i]] = sigma_contr;
        }
      }

      if constexpr (USECELLHISTANDUPDATEPHIXSLIST && !SELECTCONTINUUM &&
                    DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value()) {
        if (allcont_bfestimindex[i] >= 0) {
          phixslist.gamma_contr[allcont_bfestimindex[i]] = sigma_contr;
        }
      }

      chi_bf_sum += nnlevel * sigma_contr * (WEIGHT_BY_HEATING_FRACTION ? 1. - (nu_edge / nu) : 1.);

      if constexpr (SELECTCONTINUUM) {
        // the stimulated recombination correction can zero sigma_contr for a populated level, and
        // the fallback below must not select a continuum with a zero absorption probability
        if (nnlevel * sigma_contr > 0.) {
          lastcontindex = i;
        }
        if (chi_bf_sum > chi_bf_sum_selectionthreshold) {
          return i;
        }
      }
    }
  }

  if constexpr (SELECTCONTINUUM) {
    // the running sum never exceeded the threshold, which the roundoff of redoing the summation can
    // cause even though the threshold is below the previously-computed total: select the last
    // positive contribution. The last continuum of the window can have its keep bit clear, a zero
    // level population, or a zero corrfactor, and each of those has a zero absorption probability.
    assert_always(lastcontindex >= 0);
    return lastcontindex;
  } else {
    assert_always(std::isfinite(chi_bf_sum));

    return chi_bf_sum;
  }
}

}  // anonymous namespace

auto calculate_chi_ffheat_nnionpart(const int nonemptymgi) -> double {
  const double g_ff = 1;
  double chi_ff_nnionpart = 0.;
  const int nelements = get_nelements();
  for (int element = 0; element < nelements; element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      const double nnion = get_nnion(nonemptymgi, element, ion);
      const int ioncharge = get_ionstage(element, ion) - 1;
      chi_ff_nnionpart += pow2(ioncharge) * g_ff * nnion;
    }
  }
  const auto T_e = grid::Te_allcells[nonemptymgi];

  return chi_ff_nnionpart * 3.69255e8 / sqrt(T_e);
}

void allocate_binned_opacities() {
  const ptrdiff_t nonempty_npts_model = grid::get_nonempty_npts_model();

  assert_always(expansionopacities.empty());
  if constexpr (expansionopacities_array_on) {
    expansionopacities = MPI_shared_array<float>(nonempty_npts_model * expopac_nbins);
  }

  assert_always(thermal_emission_cumulative.empty());
  if constexpr (RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()) {
    thermal_emission_cumulative = MPI_shared_array<double>(nonempty_npts_model * expopac_nbins);
  }

  assert_always(thermal_emission_line_part.empty());
  if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
    thermal_emission_line_part = MPI_shared_array<double>(nonempty_npts_model * expopac_nbins);
    thermal_emission_line_weight_max = MPI_shared_array<float>(nonempty_npts_model * expopac_nbins);

    // every rank writes the same values
    expopac_bin_first_lineindex = MPI_shared_array<int>(expopac_nbins + 1);
    for (auto binindex = 0Z; binindex <= expopac_nbins; binindex++) {
      expopac_bin_first_lineindex[binindex] = get_expopac_bin_first_lineindex(binindex);
    }
    expopac_bin_first_segmentindex = MPI_shared_array<int>(expopac_nbins + 1);
    int nsegments_per_cell = 0;
    for (auto binindex = 0Z; binindex < expopac_nbins; binindex++) {
      expopac_bin_first_segmentindex[binindex] = nsegments_per_cell;
      const int nlines_in_bin = expopac_bin_first_lineindex[binindex + 1] - expopac_bin_first_lineindex[binindex];
      // the last segment of a bin can have fewer lines
      nsegments_per_cell += (nlines_in_bin / THERMAL_EMISSION_LINES_PER_SEGMENT) +
                            (((nlines_in_bin % THERMAL_EMISSION_LINES_PER_SEGMENT) != 0) ? 1 : 0);
    }
    expopac_bin_first_segmentindex[expopac_nbins] = nsegments_per_cell;

    bin_line_thermal_emission_fraction_to_segment_end =
        MPI_shared_array<float>(nonempty_npts_model * nsegments_per_cell);
    printlnlog(
        "[info] mem_usage: the segment table of the thermal line emission has {} segments for each of {} non-empty "
        "cells and occupies {:.3f} MB (node shared memory)",
        nsegments_per_cell, nonempty_npts_model,
        static_cast<double>(nonempty_npts_model * nsegments_per_cell) * sizeof(float) / 1024. / 1024.);
  }
}

auto calculate_kappa_continuum_true_absorption(const int nonemptymgi, const double nu) -> double {
  // the thermal pool gets all of the free-free absorption and the heating fraction of the bound-free absorption
  Phixslist phixslist_without_estimators{};
  const double chi_bf_heating =
      calculate_chi_bf_gammacontr<false, false, true>(nonemptymgi, nu, phixslist_without_estimators);
  return (calculate_chi_ffheating(nonemptymgi, nu, false) + chi_bf_heating) / grid::get_rho(nonemptymgi);
}

DEVICE_FUNC auto sample_thermal_emission(const int nonemptymgi, rngstate_type& rngstate) -> ThermalEmissionSample {
  assert_testmodeonly(RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value());

  const std::span<const double> thermal_emission_cumulative_bins =
      thermal_emission_cumulative.subspan(nonemptymgi * expopac_nbins, expopac_nbins);
  assert_always(thermal_emission_cumulative_bins.back() > 0);
  const auto rnd_integral = rng_uniform(rngstate) * thermal_emission_cumulative_bins[expopac_nbins - 1];
  const auto binindex = std::min(index_upperbound(thermal_emission_cumulative_bins, rnd_integral), expopac_nbins - 1);
  assert_testmodeonly(binindex >= 0);
  assert_testmodeonly(binindex < expopac_nbins);

  if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
    const auto bin_thermal_emission = thermal_emission_cumulative_bins[binindex] -
                                      ((binindex > 0) ? thermal_emission_cumulative_bins[binindex - 1] : 0.);
    const auto bin_line_thermal_emission = thermal_emission_line_part[(nonemptymgi * expopac_nbins) + binindex];
    // strict comparison, so that a draw of exactly zero cannot select the lines of a bin without line emission
    if (rng_uniform(rngstate) * bin_thermal_emission < bin_line_thermal_emission) {
      const int lineindex = sample_thermal_emission_line(nonemptymgi, binindex, bin_line_thermal_emission, rngstate);
      return {.nu_cmf = globals::linelist.nu[lineindex], .lineindex = lineindex};
    }
  }

  // use a linear interpolation for the frequency within the bin
  const auto bin_nu_lower = get_expopac_bin_nu_lower(binindex);
  const auto delta_nu = get_expopac_bin_nu_upper(binindex) - bin_nu_lower;
  const double nuoffset = rng_uniform(rngstate) * delta_nu;
  const double nu = bin_nu_lower + nuoffset;
  return {.nu_cmf = nu, .lineindex = -1};
}

DEVICE_FUNC void do_rpkt(Packet& pkt, const double t2, ContinuumOpacity& chi_rpkt_cont) {
  while (do_rpkt_step(pkt, t2, chi_rpkt_cont)) {
  }
}

// Emit the packet as an r-packet with the emission type emissiontype in an isotropic direction of the comoving frame.
// No other function of the packet transport sets Packet::emissiontype, and this function samples each of these
// emissions (see SAMPLE_RPKT_EMISSION). The sampled emissions are thus exactly the events that set emissiontype. A
// scattering keeps emissiontype, so it calls isotropic_scatter_rpkt() or electron_scatter_rpkt() instead.
DEVICE_FUNC void emit_rpkt(Packet& pkt, const int emissiontype) {
  pkt.type = TYPE_RPKT;
  pkt.emissiontype = emissiontype;
  set_isotropic_cmf_direction(pkt);
  pkt.em_pos = pkt.pos;
  pkt.em_time = static_cast<float>(pkt.prop_time);
  sample_rpkt_emission(pkt.rpkt_emission_sample, pkt);
}

DEVICE_FUNC void sample_rpkt_emission(RpktEmissionSample& rpkt_emission_sample, const Packet& pkt) {
  assert_testmodeonly(pkt.type == TYPE_RPKT);
  assert_always(rpkt_emission_sample.nemissiontype_updates < std::numeric_limits<int>::max());
  rpkt_emission_sample.nemissiontype_updates++;
  if (item_replaces_sample(rpkt_emission_sample.nemissiontype_updates,
                           get_rank_and_packet_number_key(globals::my_rank, pkt.number))) {
    rpkt_emission_sample = RpktEmissionSample{
        .nemissiontype_updates = rpkt_emission_sample.nemissiontype_updates,
        .emissiontype = pkt.emissiontype,
        .absorptiontype = pkt.absorptiontype,
        .absorptionfreq = static_cast<float>(pkt.absorptionfreq),
        .em_pos =
            {
                static_cast<float>(pkt.em_pos[0]),
                static_cast<float>(pkt.em_pos[1]),
                static_cast<float>(pkt.em_pos[2]),
            },
        .em_time = pkt.em_time,
    };
  }
}

DEVICE_FUNC void sample_rpkt_emission([[maybe_unused]] const NoRpktEmissionSample& rpkt_emission_sample,
                                      [[maybe_unused]] const Packet& pkt) {}

template <bool USECELLHISTANDUPDATEPHIXSLIST>
void calculate_chi_rpkt_cont(const double nu_cmf, ContinuumOpacity& chi_rpkt_cont, const int nonemptymgi) {
  assert_testmodeonly(grid::thick_allcells[nonemptymgi] != grid::CellThickness::THICK);
  if ((nonemptymgi == chi_rpkt_cont.nonemptymgi) && (globals::timestep == chi_rpkt_cont.timestep) &&
      (fabs((chi_rpkt_cont.nu / nu_cmf) - 1.0) < 1e-4)) {
    // calculated values are a match already
    return;
  }

  const auto nne = grid::get_nne(nonemptymgi);

  // free-free absorption
  chi_rpkt_cont.chi_freefree_heat = calculate_chi_ffheating(nonemptymgi, nu_cmf, USECELLHISTANDUPDATEPHIXSLIST);

  // Thomson scattering on free electrons
  chi_rpkt_cont.chi_escatter = SIGMA_T * nne;

  // bound-free absorption
  chi_rpkt_cont.chi_boundfree =
      calculate_chi_bf_gammacontr<USECELLHISTANDUPDATEPHIXSLIST>(nonemptymgi, nu_cmf, chi_rpkt_cont.phixslist);

  chi_rpkt_cont.nonemptymgi = nonemptymgi;
  chi_rpkt_cont.timestep = globals::timestep;
  chi_rpkt_cont.nu = nu_cmf;
}

// specialize calculate_chi_rpkt_cont templates with true and false:
template void calculate_chi_rpkt_cont<true>(const double nu_cmf, ContinuumOpacity& chi_rpkt_cont,
                                            const int nonemptymgi);
template void calculate_chi_rpkt_cont<false>(const double nu_cmf, ContinuumOpacity& chi_rpkt_cont,
                                             const int nonemptymgi);

// broadcast the binned opacities of the cells that belong to the root rank to all node leaders
void MPI_Bcast_binned_opacities(const ptrdiff_t nstart_nonempty, const ptrdiff_t ndo_nonempty, const int root_node_id) {
  if (globals::rank_in_node == 0) {
    assert_always(nstart_nonempty >= 0);
    if constexpr (expansionopacities_array_on) {
      MPI_Bcast_safe(expansionopacities.subspan(nstart_nonempty * expopac_nbins, ndo_nonempty * expopac_nbins),
                     root_node_id, globals::mpi_comm_internode);
    }

    if constexpr (RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()) {
      MPI_Bcast_safe(thermal_emission_cumulative.subspan(nstart_nonempty * expopac_nbins, ndo_nonempty * expopac_nbins),
                     root_node_id, globals::mpi_comm_internode);
    }

    if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
      MPI_Bcast_safe(thermal_emission_line_part.subspan(nstart_nonempty * expopac_nbins, ndo_nonempty * expopac_nbins),
                     root_node_id, globals::mpi_comm_internode);
      MPI_Bcast_safe(
          thermal_emission_line_weight_max.subspan(nstart_nonempty * expopac_nbins, ndo_nonempty * expopac_nbins),
          root_node_id, globals::mpi_comm_internode);
      const ptrdiff_t nsegments_per_cell = expopac_bin_first_segmentindex[expopac_nbins];
      MPI_Bcast_safe(bin_line_thermal_emission_fraction_to_segment_end.subspan(nstart_nonempty * nsegments_per_cell,
                                                                               ndo_nonempty * nsegments_per_cell),
                     root_node_id, globals::mpi_comm_internode);
    }
  }
}

// Calculate the binned opacities of one cell: within each wavelength bin, the Sobolev optical
// depths of all lines are combined into a single effective opacity for the bin. Called when
// RPKT_USE_BINNED_OPACITIES or VPKT_USE_BINNED_OPACITIES replaces the line-by-line opacity for
// r-packets or virtual packets, and also when RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY is set.
void calculate_binned_opacities(const int nonemptymgi) {
  const auto rho = grid::get_rho(nonemptymgi);

  const auto sys_time_start_calc = std::chrono::steady_clock::now();
  const auto temperature = grid::Te_allcells[nonemptymgi];

  printlog("calculating binned opacities for cell {}...", grid::get_mgi_of_nonemptymgi(nonemptymgi));

  const auto t_mid = globals::timesteps[globals::timestep].mid;
  const double proper_time_since_explosion = t_mid / grid::get_lorentz_factor(nonemptymgi);

  // find the first line with nu below the upper limit of the first bin
  int lineindex = static_cast<int>(
      std::ranges::lower_bound(globals::linelist.nu, get_expopac_bin_nu_upper(0), std::ranges::greater{}) -
      globals::linelist.nu.begin());

  // the populations of all levels in the cell
  std::vector<double> levelpops(get_includedlevels());
  for (int element = 0; element < get_nelements(); element++) {
    for (int ion = 0; ion < get_nions(element); ion++) {
      const auto uniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
      for (int level = 0; level < get_nlevels(element, ion); level++) {
        levelpops[uniquelevelindexstart + level] = calculate_levelpop(nonemptymgi, element, ion, level);
      }
    }
  }

  double thermal_emission_cumulative_sum = 0.;

  std::vector<double> bin_line_thermal_emission_weight_sum_at_segment_end;

  for (auto binindex = 0Z; binindex < expopac_nbins; binindex++) {
    double bin_linesum = 0.;
    // the sum of nu B_nu(nu, T_e) w(tau) over the lines of the bin (see get_line_thermal_emission_weight())
    double bin_line_thermal_emission_weight_sum = 0.;
    double bin_line_thermal_emission_weight_max = 0.;
    int nlines_in_segment = 0;
    bin_line_thermal_emission_weight_sum_at_segment_end.clear();
    const auto nu_lower = get_expopac_bin_nu_lower(binindex);

    while (lineindex < globals::nlines && globals::linelist.nu[lineindex] >= nu_lower) {
      const auto tau_line = get_tau_sobolev(lineindex, levelpops, proper_time_since_explosion);
      const auto linelambda = 1e8 * CLIGHT / globals::linelist.nu[lineindex];
      bin_linesum += (linelambda / expopac_deltalambda) * get_binned_opacity_line_weight(tau_line);
      if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
        const auto line_thermal_emission_weight = get_line_thermal_emission_weight(lineindex, tau_line, temperature);
        bin_line_thermal_emission_weight_sum += line_thermal_emission_weight;
        bin_line_thermal_emission_weight_max =
            std::max(bin_line_thermal_emission_weight_max, line_thermal_emission_weight);
        nlines_in_segment++;
        if (nlines_in_segment == THERMAL_EMISSION_LINES_PER_SEGMENT) {
          bin_line_thermal_emission_weight_sum_at_segment_end.push_back(bin_line_thermal_emission_weight_sum);
          nlines_in_segment = 0;
        }
      }
      lineindex++;
    }
    // opacity in units of [cm^2/g]
    const auto bin_kappa_bb = static_cast<float>(1. / (CLIGHT * t_mid * rho) * bin_linesum);
    assert_always(std::isfinite(bin_kappa_bb));

    if constexpr (expansionopacities_array_on) {
      expansionopacities[(nonemptymgi * expopac_nbins) + binindex] = bin_kappa_bb;
    }

    if constexpr (RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()) {
      const auto nu_upper = get_expopac_bin_nu_upper(binindex);
      const auto nu_mid = (nu_upper + nu_lower) / 2.;
      const auto bin_kappa_cont = calculate_kappa_continuum_true_absorption(nonemptymgi, nu_mid);

      const auto planck_val = radfield::planck(nu_mid, temperature);
      const auto delta_nu = nu_upper - nu_lower;

      if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
        // the line part has the Planck function and the frequency of each line (see
        // get_line_thermal_emission_weight()), and the continuum part has the values at the middle of the bin
        const auto bin_line_thermal_emission =
            bin_line_thermal_emission_weight_sum * get_line_thermal_emission_factor(nonemptymgi);
        thermal_emission_line_part[(nonemptymgi * expopac_nbins) + binindex] = bin_line_thermal_emission;
        thermal_emission_cumulative_sum += bin_line_thermal_emission + (bin_kappa_cont * planck_val * delta_nu);

        // Rounded up, so that the acceptance probability of each line of the rejection method is at most one. A
        // build with fast-math can read a subnormal float as zero, so the stored value is a normal float.
        thermal_emission_line_weight_max[(nonemptymgi * expopac_nbins) + binindex] =
            std::max(std::nextafter(static_cast<float>(bin_line_thermal_emission_weight_max),
                                    std::numeric_limits<float>::infinity()),
                     std::numeric_limits<float>::min());

        if (nlines_in_segment > 0) {
          bin_line_thermal_emission_weight_sum_at_segment_end.push_back(bin_line_thermal_emission_weight_sum);
        }
        const ptrdiff_t bin_first_segmentindex = expopac_bin_first_segmentindex[binindex];
        const ptrdiff_t nsegments_in_bin = std::ssize(bin_line_thermal_emission_weight_sum_at_segment_end);
        assert_always(nsegments_in_bin == expopac_bin_first_segmentindex[binindex + 1] - bin_first_segmentindex);
        const ptrdiff_t nsegments_per_cell = expopac_bin_first_segmentindex[expopac_nbins];
        for (auto segmentindex_in_bin = 0Z; segmentindex_in_bin < nsegments_in_bin; segmentindex_in_bin++) {
          bin_line_thermal_emission_fraction_to_segment_end[(nonemptymgi * nsegments_per_cell) +
                                                            bin_first_segmentindex + segmentindex_in_bin] =
              (bin_line_thermal_emission_weight_sum > 0.)
                  ? static_cast<float>(bin_line_thermal_emission_weight_sum_at_segment_end[segmentindex_in_bin] /
                                       bin_line_thermal_emission_weight_sum)
                  : 0.F;
        }
      } else {
        // Only the thermalised fraction of the line absorption is a true absorption. bin_kappa_bb is for a path of c
        // * t_mid in the rest frame, and the comoving opacity is for a path of c * proper_time_since_explosion.
        const auto kappa_planck = ((RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value() * bin_kappa_bb *
                                    grid::get_lorentz_factor(nonemptymgi)) +
                                   bin_kappa_cont) *
                                  planck_val;
        thermal_emission_cumulative_sum += kappa_planck * delta_nu;
      }

      thermal_emission_cumulative[(nonemptymgi * expopac_nbins) + binindex] = thermal_emission_cumulative_sum;
    }
  }
  const auto expansion_opacity_duration =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_calc).count();
  printlnlog("took {:.1f} seconds", expansion_opacity_duration);
}
