// Virtual packets (optional VPKT mode): at real-packet emission and scattering events, virtual
// packets are launched toward predefined observer directions and their optical-depth-weighted
// energies are accumulated into viewing-angle-dependent (and optionally polarised) spectra.
//
// Bulla, Sim & Kromer (2015), MNRAS, 450, 967-981, doi:10.1093/mnras/stv657, describe the virtual-packet scheme
// and the polarised radiative transfer it feeds.

#include "vpkt.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <ios>
#include <iterator>
#include <print>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <vector>

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "globals.h"
#include "grid.h"
#include "input.h"
#include "inputfilestream.h"
#include "ltepop.h"
#include "mpi_logging.h"
#include "outputfilestream.h"
#include "packet.h"
#include "rpkt.h"
#include "sn3d.h"
#include "vectors.h"

namespace vpkt {
namespace {

static_assert(!VPKT_ON || POL_ON,
              "POL_ON must be true if VPKT_ON is true because vpkt needs stokes parameters to be tracked");

static_assert(!VPKT_ON || DIPOLE,
              "DIPOLE must be true if VPKT_ON is true, because a virtual packet uses the dipole phase function");

static_assert(!VPKT_WRITE_CONTRIBS || VPKT_ON, "VPKT_WRITE_CONTRIBS does nothing without VPKT_ON");

static_assert(!VPKT_USE_BINNED_OPACITIES || VPKT_ON, "VPKT_USE_BINNED_OPACITIES does nothing without VPKT_ON");

#ifdef GPU_ON
// the vpkt code keeps thread-local buffers and writes files from the packet loop
static_assert(!VPKT_ON, "VPKT_ON is not supported in a GPU build");
#endif

struct StokesParams {
  double I = 0.;
  double Q = 0.;
  double U = 0.;
};

struct VSpecPol {
  std::array<StokesParams, VSPEC_NUBINS> flux;
  float lower_time{NAN};
  float delta_t{NAN};
  float delta_t_in_window{NAN};  // the part of the bin inside the time window of vpkt.txt
};

std::vector<std::vector<VSpecPol>> vspecpol{};

std::array<float, VSPEC_NUBINS> lower_freq_vspec;
std::array<float, VSPEC_NUBINS> delta_freq_vspec;

int nobsdirections = 0;  // Number of observer directions
int nspectraperobsdir = 0;  // Number of virtual packet spectra per observer direction (total + elements switched off)
std::vector<Vec3d> obsdirs;
std::vector<std::tuple<Vec3d, Vec3d>> obsdirs_meridian;  // the exact meridian frame of each observer
double vspec_timemin_input;
double vspec_timemax_input;
int nwavelengthranges = 0;  // Number of wavelength ranges

std::vector<double> vspec_numin_input;
std::vector<double> vspec_numax_input;
double tau_max_vpkt;

std::vector<int> opacityexclusions;  // vector of opacity contribution setups:
                                     // 0: full opacity
                                     // -1: no line opacity; -2: no bf opacity; -3: no ff opacity; -4: no es opacity,
                                     // +ve: exclude element with atomic number's contribution to bound-bound opacity
// per-thread accumulated optical depths (one per opacity-choice spectrum), since vpkts are traced
// from within the OpenMP/stdpar-parallel packet loop
THREADLOCALONHOST std::vector<double> tau_vpkt;

std::ofstream vpkt_contrib_file;
PaddedMutex vpkt_contrib_file_mutex;

struct VGrid {
  std::vector<std::vector<StokesParams>> flux;
  double yvel{NAN};
  double zvel{NAN};
};

std::array<std::array<VGrid, VGRID_NZ>, VGRID_NY> vgrid;

int grid_nwavelengthranges{};
double tmin_grid;
double tmax_grid;
std::vector<double> nu_grid_min;
std::vector<double> nu_grid_max;
bool vgrid_on;

const double dlogt_vspec = (std::log(VSPEC_TIMEMAX) - std::log(VSPEC_TIMEMIN)) / VSPEC_TIMEBINS;
const double dlognu_vspec = (std::log(VSPEC_NUMAX) - std::log(VSPEC_NUMIN)) / VSPEC_NUBINS;

// Virtual packet is killed when tau reaches tau_max_vpkt for ALL the different setups
// E.g. imagine that a packet in the first setup (all elements included) reaches tau = tau_max_vpkt
// because of the element Zi. If we remove Zi, tau now could be lower than tau_max_vpkt and could
// thus contribute to the spectrum.
constexpr auto all_taus_past_taumax(std::vector<double>& tau, const double tau_max) -> bool {
  return std::ranges::all_of(tau, [tau_max](const double tau_i) { return tau_i > tau_max; });
}

// true if the rest frame frequency is inside one of the configured spectrum wavelength ranges
[[nodiscard]] auto nu_rf_is_in_spectrum_range(const double nu_rf) -> bool {
  for (int i = 0; i < nwavelengthranges; i++) {
    if (nu_rf > vspec_numin_input[i] && nu_rf < vspec_numax_input[i]) {
      return true;
    }
  }
  return false;
}

// true if the union of the spectrum wavelength ranges covers the frequency interval [numin, numax]
[[nodiscard]] auto nu_interval_is_in_spectrum_ranges(const double numin, const double numax) -> bool {
  double nu_covered_up_to = numin;
  bool extended = true;
  while (nu_covered_up_to < numax && extended) {
    extended = false;
    for (int i = 0; i < nwavelengthranges; i++) {
      if (vspec_numin_input[i] <= nu_covered_up_to && nu_covered_up_to < vspec_numax_input[i]) {
        nu_covered_up_to = vspec_numax_input[i];
        extended = true;
      }
    }
  }
  return nu_covered_up_to >= numax;
}

// Add an escaping virtual packet's Stokes I, Q and U contributions to the observer's time/frequency spectrum
void add_to_vspecpol(const double nu_rf, const double e_rf, const double prob, const double q_rf, const double u_rf,
                     const int obsdirindex, const int opachoiceindex, const double t_arrive) {
  // Need to decide in which (1) time and (2) frequency bin the vpkt is escaping

  if (t_arrive <= VSPEC_TIMEMIN || t_arrive >= VSPEC_TIMEMAX || nu_rf <= VSPEC_NUMIN || nu_rf >= VSPEC_NUMAX) {
    return;
  }

  const auto nt = static_cast<int>(get_logbinindex(t_arrive, VSPEC_TIMEMIN, dlogt_vspec, VSPEC_TIMEBINS));
  const auto nnu = static_cast<int>(get_logbinindex(nu_rf, VSPEC_NUMIN, dlognu_vspec, VSPEC_NUBINS));

  const int ind_comb = (nspectraperobsdir * obsdirindex) + opachoiceindex;
  const double pktcontrib = e_rf / vspecpol[nt][ind_comb].delta_t_in_window / delta_freq_vspec[nnu] / 4.e12 / PI /
                            PARSEC / PARSEC / globals::nprocs * 4 * PI;

  atomicadd(vspecpol[nt][ind_comb].flux[nnu].I, prob * pktcontrib);
  atomicadd(vspecpol[nt][ind_comb].flux[nnu].Q, prob * q_rf * pktcontrib);
  atomicadd(vspecpol[nt][ind_comb].flux[nnu].U, prob * u_rf * pktcontrib);
}

// Add an escaping virtual packet to the optional velocity-space map, binned by the emitting material's
// velocity projected onto the plane perpendicular to the observer direction
void add_to_vpkt_grid(const double e_rf, const double prob, const double stokes_q, const double stokes_u,
                      const Vec3d& vel, const int wlbin, const int obsdirindex, const Vec3d& obsdir) {
  double vref1{NAN};
  double vref2{NAN};

  // The rotation formula below divides by (1 + obsdir[0]), so an observer within this angle of the
  // -x axis takes the fixed basis (-y, +z). That is the limit of the formula along the equator. The
  // formula has no single limit at -x, because the basis turns with the azimuth of the approach. The +x
  // case only avoids the needless work of a rotation by ~0.
  constexpr double pole_alignment_tol = 1e-8;
  if (obsdir[0] > (1. - pole_alignment_tol)) {
    // if obsdir = +x , vref1 = vy and vref2 = vz
    vref1 = vel[1];
    vref2 = vel[2];
  } else if (obsdir[0] < (-1. + pole_alignment_tol)) {
    // if obsdir = -x , vref1 = -vy and vref2 = vz (a right-handed basis with obsdir)
    vref1 = -vel[1];
    vref2 = vel[2];
  } else {
    // rotate the velocity into the plane that the observer sees
    // Rotate velocity from (x,y,z) to (obsdir,vref1,vref2) so that x corresponds to obsdir
    const double crossterm = obsdir[1] * obsdir[2] / (1 + obsdir[0]);
    vref1 = (-obsdir[1] * vel[0]) + ((obsdir[0] + (pow2(obsdir[2]) / (1 + obsdir[0]))) * vel[1]) - (crossterm * vel[2]);
    vref2 = (-obsdir[2] * vel[0]) - (crossterm * vel[1]) + ((obsdir[0] + (pow2(obsdir[1]) / (1 + obsdir[0]))) * vel[2]);
  }

  // Outside the grid
  if (fabs(vref1) >= globals::vmax || fabs(vref2) >= globals::vmax) {
    return;
  }

  // Bin size

  // vgrid cell (can be different to propagation cell size)
  // the division can round up to the bin count for a velocity within rounding of -vmax
  const int ny = std::min(static_cast<int>((globals::vmax - vref1) / (2 * globals::vmax / VGRID_NY)), VGRID_NY - 1);
  const int nz = std::min(static_cast<int>((globals::vmax - vref2) / (2 * globals::vmax / VGRID_NZ)), VGRID_NZ - 1);

  // Add contribution
  atomicadd(vgrid[ny][nz].flux[wlbin][obsdirindex].I, prob * e_rf);
  atomicadd(vgrid[ny][nz].flux[wlbin][obsdirindex].Q, prob * stokes_q * e_rf);
  atomicadd(vgrid[ny][nz].flux[wlbin][obsdirindex].U, prob * stokes_u * e_rf);
}

auto trace_vpkt_direction(const Packet& rpkt, const double t_arrive, const double nu_rf, const double e_rf,
                          const int obsdirindex, const enum packet_type type_before_rpkt, std::string& vpkt_contrib_row)
    -> bool {
  const auto& obsdir = obsdirs[obsdirindex];

  auto cellindex = rpkt.cellindex;
  // The vpkt leaves from the real packet's position with the same comoving-frame frequency (nu_cmf does not
  // depend on direction, only nu_rf does), so the same lines lie ahead of it and it can inherit the real
  // packet's line list position.
  auto next_trans = rpkt.next_trans;
  auto e_cmf = rpkt.e_cmf;
  auto nu_cmf = rpkt.nu_cmf;
  auto vpktpos = rpkt.pos;

  bool end_packet = false;
  const double t_start = rpkt.prop_time;
  double t_future = t_start;

  // The cell's material state (level populations, rho, and the binned opacities) was calculated
  // for the middle of the current timestep, so t_gridstate is the reference time when scaling those
  // quantities to the packet's own time as it propagates outwards through the expanding ejecta.
  const double t_gridstate = globals::timesteps[globals::timestep].mid;

  tau_vpkt.assign(nspectraperobsdir, 0.);  // sizes this thread's copy on first use and zeroes it

  atomicadd(nvpkt_created, 1);

  const auto vel_vec = get_velocity(rpkt.pos, t_start);

  // Electron scattering event: dipole function

  // MACROATOM, KPKT, and line scattering: isotropic in the comoving frame
  double pn{1 / (4 * PI)};
  // normalised Stokes parameters in the rest frame (RF)
  double q_rf{0.};
  double u_rf{0.};
  if (type_before_rpkt == TYPE_RPKT) {
    // Transform Stokes Parameters from the RF to the CMF
    const auto [old_dir_cmf, q_i_cmf, u_i_cmf] = POL_ON
                                                     ? frame_transform(rpkt.dir, rpkt.stokes_q, rpkt.stokes_u, vel_vec)
                                                     : std::make_tuple(angle_ab(rpkt.dir, vel_vec), 0., 0.);

    // Need to rotate Stokes Parameters in the scattering plane

    const auto obs_cmf = angle_ab(obsdir, vel_vec);
    // At a pole, meridian() of the direction after the round trip through the comoving frame has a random
    // orientation. The meridian frame of the observer is exact.
    std::tie(std::ignore, q_rf, u_rf, pn) =
        scatter_polarisation_to_rf(old_dir_cmf, obs_cmf, q_i_cmf, u_i_cmf, vel_vec, obsdirs_meridian[obsdirindex]);

  } else {
    assert_testmodeonly(type_before_rpkt == TYPE_KPKT || type_before_rpkt == TYPE_MA);
  }

  // pn is the probability per unit solid angle in the comoving frame, and the vpkt has a fixed rest-frame
  // direction n. The solid-angle ratio is dOmega_cmf / dOmega_rf = (1 - v^2/c^2) / (1 - n.v/c)^2, because angle_ab()
  // gives the exact aberration of a real packet for both values of USE_RELATIVISTIC_DOPPLER_SHIFT.
  pn *= (1. - (dot(vel_vec, vel_vec) / CLIGHTSQUARED)) / pow2(1. - (dot(obsdir, vel_vec) / CLIGHT));

  // compute the optical depth to boundary

  int nonemptymgi = grid::get_propcell_nonemptymgi(cellindex);
  THREADLOCALONHOST auto chi_vpkt_cont = ContinuumOpacity{false};

  while (!end_packet) {
    // distance to the next cell
    const auto [boundarydist, next_cellindex] = grid::boundary_distance(obsdir, vpktpos, t_future, cellindex);
    if (nonemptymgi < 0) {
      next_trans = -1;
    } else if (boundarydist > 0) {
      const auto doppler = calculate_doppler_nucmf_on_nurf(vpktpos, obsdir, t_future);
      const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);
      calculate_chi_rpkt_cont<false>(nu_cmf, chi_vpkt_cont, nonemptymgi);

      // ratio of the number densities when the packet crosses this cell to those of the grid state the
      // opacities were calculated from
      const double densityscalefactor = pow3(t_gridstate / t_future);

      // Scale each continuum process by its own power of the density rather than by a single common
      // factor. Electron scattering (sigma_T * nne) and bound-free (nnlevel * sigma_bf) are linear in a
      // number density, but free-free (nnion * nne) is quadratic. NB: the stimulated recombination that
      // is subtracted inside chi_boundfree is also quadratic in density, but it is not separable from the
      // sum that calculate_chi_bf_gammacontr() returns, so bound-free is scaled as purely linear here.
      const double chi_escatter = chi_vpkt_cont.chi_escatter * densityscalefactor;
      const double chi_bf = chi_vpkt_cont.chi_boundfree * densityscalefactor;
      const double chi_ff = chi_vpkt_cont.chi_freefree_heat * pow2(densityscalefactor);

      const double chi_cont = chi_escatter + chi_bf + chi_ff;

      for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
        double chi_cont_thischoice = chi_cont;
        if (opacityexclusions[opacchoiceindex] == -2) {
          chi_cont_thischoice -= chi_bf;
        } else if (opacityexclusions[opacchoiceindex] == -3) {
          chi_cont_thischoice -= chi_ff;
        } else if (opacityexclusions[opacchoiceindex] == -4) {
          chi_cont_thischoice -= chi_escatter;
        }
        tau_vpkt[opacchoiceindex] += chi_cont_thischoice * boundarydist * doppler;
      }

      // kill vpkt with high optical depth
      if (all_taus_past_taumax(tau_vpkt, tau_max_vpkt)) {
        return false;
      }

      const Vec3d pos_boundary{
          vpktpos[0] + (obsdir[0] * boundarydist),
          vpktpos[1] + (obsdir[1] * boundarydist),
          vpktpos[2] + (obsdir[2] * boundarydist),
      };

      const double nu_cmf_boundary = std::min(
          nu_rf * calculate_doppler_nucmf_on_nurf(pos_boundary, obsdir, t_future + (boundarydist / CLIGHT_PROP)),
          nu_cmf);

      const double dnu_on_dl = (nu_cmf_boundary - nu_cmf) / boundarydist;

      // The comoving frequency decreases strictly along the path. A gradient that is not negative and finite
      // comes from rounding, when boundarydist is too short to change the frequency. The packet then reaches
      // no line resonance in this cell, and it takes only the continuum opacity above. Without this test
      // get_linedistance() gives an infinite distance, and the loops below add every remaining line.
      // do_rpkt_step() has the same test.
      const bool nu_cmf_decreases = std::isfinite(dnu_on_dl) && (dnu_on_dl < 0.);

      // Trace individual lines from nu_cmf until dist_limit. Returns false when all vpkt opacity setups exceed tau_max.
      const auto trace_lines_to_dist = [&](const double dist_limit) -> bool {
        while (true) {
          const int lineindex = closest_transition(nu_cmf, next_trans, globals::linelist.nu);

          if (lineindex < 0) {
            next_trans = globals::nlines + 1;
            break;
          }
          const double nutrans = globals::linelist.nu[lineindex];

          next_trans = lineindex + 1;

          const auto ldist = get_linedistance(t_future, nu_cmf, nutrans, dnu_on_dl);

          if (ldist > dist_limit) {
            next_trans--;
            break;
          }

          const double t_line = t_future + (ldist / CLIGHT_PROP);

          const int element = globals::linelist.elementindex[lineindex];
          const int ion = globals::linelist.ionindex[lineindex];
          const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
          const auto lower_uniquelevelindex = globals::linelist.uniquelevelindex_lower[lineindex];
          const auto upper_uniquelevelindex = globals::linelist.uniquelevelindex_upper[lineindex];
          const int lower = lower_uniquelevelindex - ionuniquelevelindexstart;
          const int upper = upper_uniquelevelindex - ionuniquelevelindexstart;

          const double B_ul = globals::linelist.B_ul[lineindex];
          const double B_lu = globals::linelist.B_lu[lineindex];

          const auto n_u = calculate_levelpop(nonemptymgi, element, ion, upper);
          const auto n_l = calculate_levelpop(nonemptymgi, element, ion, lower);
          // The level populations belong to the grid state at t_gridstate, but the packet only reaches this
          // line resonance at t_line, by which time the ejecta have expanded further. Scale them with
          // n ∝ t^-3, exactly as densityscalefactor does for the continuum opacity. Combined with the factor of
          // t_line in the Sobolev optical depth this gives the expected tau_sobolev ∝ t^-2.
          const double popscalefactor = pow3(t_gridstate / t_line);
          const double proper_time_since_explosion = t_line / lorentz_factor;
          const double tau_line = std::max(
              0., ((B_lu * n_l) - (B_ul * n_u)) * popscalefactor * HCLIGHTOVERFOURPI * proper_time_since_explosion);

          // Check on the element to exclude (or -1 for no line opacity)
          const int Z = get_atomicnumber(element);
          for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
            if (opacityexclusions[opacchoiceindex] != -1 && (opacityexclusions[opacchoiceindex] != Z)) {
              tau_vpkt[opacchoiceindex] += tau_line;
            }
          }

          // kill vpkt with high optical depth
          if (all_taus_past_taumax(tau_vpkt, tau_max_vpkt)) {
            return false;
          }
        }

        return true;
      };
      if constexpr (VPKT_USE_BINNED_OPACITIES) {
        // -1 means below the wavelength grid, in which case there is continuum opacity but no binned opacity
        const auto binindex_start =
            std::max(get_linearbinindex(1e8 * CLIGHT / nu_cmf, expopac_lambdamin, expopac_deltalambda), -1Z);

        if (nu_cmf_decreases && binindex_start < expopac_nbins) {
          // trace line-by-line from nu_cmf to the next bin edge, because the binned opacity at nu_cmf includes
          // lines with nu > nu_cmf
          const auto first_bin_edge_nu =
              (binindex_start < 0) ? get_expopac_bin_nu_upper(0) : get_expopac_bin_nu_lower(binindex_start);
          const auto first_bin_edge_dist = get_linedistance(t_future, nu_cmf, first_bin_edge_nu, dnu_on_dl);
          const double line_by_line_limit = std::min(first_bin_edge_dist, boundarydist);
          // next_trans still holds the line position of the r-packet, so the line that emitted it is excluded
          if (!trace_lines_to_dist(line_by_line_limit)) {
            return false;
          }

          double dist = line_by_line_limit;

          if (dist < boundarydist) {
            // continue with the binned opacities for the next full bins
            for (auto binindex = binindex_start + 1; binindex < expopac_nbins; binindex++) {
              const auto next_bin_edge_nu = get_expopac_bin_nu_lower(binindex);
              const auto binedgedist = get_linedistance(t_future, nu_cmf, next_bin_edge_nu, dnu_on_dl);

              const double bin_path_end_dist = std::min(binedgedist, boundarydist);
              const double t_bin_entry = t_future + (dist / CLIGHT_PROP);
              const double t_bin_path_mid = t_future + ((dist + bin_path_end_dist) / 2. / CLIGHT_PROP);

              const auto kappa = expansionopacities[(nonemptymgi * expopac_nbins) + binindex];
              // kappa_exp * rho = (1 / (c t)) * sum_lines (lambda_line / delta_lambda) * weight(tau_sobolev),
              // tabulated at t_gridstate (see BINNED_OPACITY_LINE_WEIGHT). With tau_sobolev ∝ t^-2, kappa_exp * rho
              // ∝ t^-3. The vpkt reaches the line resonances of the bin at times between t_bin_entry and the end of
              // the path. With the LINEBINNED weight, the t^-3 factor at t_bin_path_mid gives the sum of the
              // line-by-line tau_sobolev with an error of second order in delta_lambda / lambda. For the other
              // weights, the t^-3 factor is the optically thin limit, because the bins do not keep the tau_sobolev of
              // each line.
              const double chi_bb_expansionopac = kappa * grid::get_rho(nonemptymgi) *
                                                  pow3(t_gridstate / t_bin_path_mid) *
                                                  get_expopac_pathfactor(t_bin_entry, next_bin_edge_nu, dnu_on_dl);

              const double tau_bin = chi_bb_expansionopac * (bin_path_end_dist - dist);
              dist = bin_path_end_dist;

              for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
                if (opacityexclusions[opacchoiceindex] != -1) {
                  tau_vpkt[opacchoiceindex] += tau_bin;
                }
              }

              // kill vpkt with high optical depth
              if (all_taus_past_taumax(tau_vpkt, tau_max_vpkt)) {
                return false;
              }

              if (dist >= boundarydist) {
                break;
              }
            }
            // the bin walk passes lines without a line position, so the next segment searches from nu_cmf
            next_trans = -1;
          }
        }  // if (binindex_start < expopac_nbins)
      } else {
        if (nu_cmf_decreases && !trace_lines_to_dist(boundarydist)) {
          return false;
        }
      }
    }

    // virtual packet is still at the starting position
    // move it to cell boundary and go to next cell

    move_pkt_withtime(vpktpos, obsdir, t_future, nu_rf, nu_cmf, e_rf, e_cmf, boundarydist);

    if (next_cellindex >= 0) {
      if (next_cellindex != cellindex) {
        // snap the position onto the crossed cell boundary so that rounding errors cannot
        // accumulate over many crossings (same-cell returns from boundary_distance() due to
        // max_path_step leave the packet mid-cell and must not be snapped)
        grid::snap_pos_to_cell(vpktpos, t_future, next_cellindex);
      }
      cellindex = next_cellindex;
      nonemptymgi = grid::get_propcell_nonemptymgi(cellindex);
      // kill vpkt with pass through a thick cell
      if (nonemptymgi >= 0 && grid::thick_allcells[nonemptymgi] != grid::CellThickness::THIN) {
        return false;
      }
    } else {
      end_packet = true;
    }
  }

  // increment the number of escaped virtual packet in the given timestep
  if (type_before_rpkt == TYPE_RPKT) {
    atomicadd(nvpkt_esc_from_rpkt, 1);
  } else if (type_before_rpkt == TYPE_KPKT) {
    atomicadd(nvpkt_esc_from_kpkt, 1);
  } else if (type_before_rpkt == TYPE_MA) {
    atomicadd(nvpkt_esc_from_macroatom, 1);
  }

  // Final Stokes vector

  if constexpr (VPKT_WRITE_CONTRIBS) {
    std::format_to(std::back_inserter(vpkt_contrib_row), " {:g} {:g}", t_arrive / DAY, nu_rf);
  }

  // A vpkt can also be traced because the real packet's absorption frequency is inside a wavelength
  // range while nu_rf is not (see the selection in trace_vpkts()). Such a vpkt exists for
  // the vpackets.out row only. Its flux must stay out of the spectrum, because the bins outside the
  // ranges would receive only this correlated subset of the packets.
  const bool in_spectrum_range = nu_rf_is_in_spectrum_range(nu_rf);

  for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
    const double prob = pn * std::exp(-tau_vpkt[opacchoiceindex]);

    assert_always(std::isfinite(prob));

    if (in_spectrum_range) {
      add_to_vspecpol(nu_rf, e_rf, prob, q_rf, u_rf, obsdirindex, opacchoiceindex, t_arrive);
    }

    if constexpr (VPKT_WRITE_CONTRIBS) {
      std::format_to(std::back_inserter(vpkt_contrib_row), " {:g}", e_rf * prob);
    }
  }

  // vpkt grid

  if (vgrid_on) {
    const double prob = pn * exp(-tau_vpkt[0]);

    for (int wlbin = 0; wlbin < grid_nwavelengthranges; wlbin++) {
      if ((nu_rf > nu_grid_min[wlbin] && nu_rf < nu_grid_max[wlbin]) &&
          (t_arrive > tmin_grid && t_arrive < tmax_grid))  // Frequency selection
      {  // Time selection
        add_to_vpkt_grid(e_rf, prob, q_rf, u_rf, vel_vec, wlbin, obsdirindex, obsdir);
      }
    }
  }
  return true;  // the virtual packet escaped in this direction
}

void init_vspecpol() {
  vspecpol.resize(VSPEC_TIMEBINS, {});

  const int indexmax = nspectraperobsdir * nobsdirections;
  for (int p = 0; p < VSPEC_TIMEBINS; p++) {
    vspecpol[p].resize(indexmax, {});
  }

  for (int m = 0; m < VSPEC_NUBINS; m++) {
    lower_freq_vspec[m] = static_cast<float>(get_loggrid_edge(VSPEC_NUMIN, dlognu_vspec, m));
    delta_freq_vspec[m] = static_cast<float>(get_loggrid_edge(VSPEC_NUMIN, dlognu_vspec, m + 1) - lower_freq_vspec[m]);
  }

  // the time bins have a logarithmic spacing, as the frequency bins above
  for (int n = 0; n < VSPEC_TIMEBINS; n++) {
    for (int ind_comb = 0; ind_comb < indexmax; ind_comb++) {
      vspecpol[n][ind_comb].lower_time = static_cast<float>(get_loggrid_edge(VSPEC_TIMEMIN, dlogt_vspec, n));
      vspecpol[n][ind_comb].delta_t =
          static_cast<float>(get_loggrid_edge(VSPEC_TIMEMIN, dlogt_vspec, n + 1) - vspecpol[n][ind_comb].lower_time);
      vspecpol[n][ind_comb].delta_t_in_window =
          static_cast<float>(std::min(get_loggrid_edge(VSPEC_TIMEMIN, dlogt_vspec, n + 1), vspec_timemax_input) -
                             std::max(static_cast<double>(vspecpol[n][ind_comb].lower_time), vspec_timemin_input));

      for (auto& flux : vspecpol[n][ind_comb].flux) {
        flux.I = 0.;
        flux.Q = 0.;
        flux.U = 0.;
      }
    }
  }
}

// full_precision selects the round-trip exact format for the restart files. A restart reads the
// accumulated fluxes back with read_vspecpol(), and the default 6 significant digits would make the
// result depend on how the wall time limits divided the run into jobs.
void write_vspecpol(const std::string& filename, const bool full_precision) {
  printlnlog("Writing {}", filename);
  auto vspecpol_file = full_precision ? open_uncompressed_output_file(filename) : open_output_file(filename);
  const auto print_flux = [&vspecpol_file, full_precision](const double flux) {
    if (full_precision) {
      std::print(vspecpol_file, " {:.17g}", flux);
    } else {
      std::print(vspecpol_file, " {:g}", flux);
    }
  };
  for (int ind_comb = 0; ind_comb < (nobsdirections * nspectraperobsdir); ind_comb++) {
    std::print(vspecpol_file, "{:g}", 0.);

    for (int l = 0; l < 3; l++) {
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        std::print(vspecpol_file, " {:g}",
                   (vspecpol[p][ind_comb].lower_time + (vspecpol[p][ind_comb].delta_t / 2.)) / DAY);
      }
    }

    std::println(vspecpol_file, "");

    for (int m = 0; m < VSPEC_NUBINS; m++) {
      std::print(vspecpol_file, "{:g}", (lower_freq_vspec[m] + (delta_freq_vspec[m] / 2.)));

      // Stokes I
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        print_flux(vspecpol[p][ind_comb].flux[m].I);
      }

      // Stokes Q
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        print_flux(vspecpol[p][ind_comb].flux[m].Q);
      }

      // Stokes U
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        print_flux(vspecpol[p][ind_comb].flux[m].U);
      }

      std::println(vspecpol_file, "");
    }
  }
  vspecpol_file.close();
  if (vspecpol_file.fail()) {
    fatal_crash("Could not write or close {}.", filename);
  }
}

void read_vspecpol(const int my_rank, const int nts) {
  const auto filename = std::format("vspecpol_{:04d}_ts{}.tmp", my_rank, nts);
  printlnlog("Reading {}", filename);

  auto vspecpol_file = istream_required(filename);
  std::string line;

  for (int ind_comb = 0; ind_comb < (nobsdirections * nspectraperobsdir); ind_comb++) {
    // first line is the header of times
    if (!get_noncommentline(vspecpol_file, line)) {
      fatal_crash("{} ends before the header of spectrum {}", filename, ind_comb);
    }

    // Initialise I,Q,U fluxes from temporary files
    for (int j = 0; j < VSPEC_NUBINS; j++) {
      if (!get_noncommentline(vspecpol_file, line)) {
        fatal_crash("{} ends before frequency bin {} of spectrum {}", filename, j, ind_comb);
      }
      // stream extraction with libc++ gives an error for a subnormal number, but parse_next_token() reads it
      std::string_view remainder{line};

      float c{};
      assert_always(parse_next_token(remainder, c));  // frequency bin center

      // Stokes I
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        assert_always(parse_next_token(remainder, vspecpol[p][ind_comb].flux[j].I));
      }

      // Stokes Q
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        assert_always(parse_next_token(remainder, vspecpol[p][ind_comb].flux[j].Q));
      }

      // Stokes U
      for (int p = 0; p < VSPEC_TIMEBINS; p++) {
        assert_always(parse_next_token(remainder, vspecpol[p][ind_comb].flux[j].U));
      }
    }
  }
}

void init_vpkt_grid() {
  const double ybin = 2 * globals::vmax / VGRID_NY;
  const double zbin = 2 * globals::vmax / VGRID_NZ;

  for (int n = 0; n < VGRID_NY; n++) {
    for (int m = 0; m < VGRID_NZ; m++) {
      const double yvel = globals::vmax - ((n + 0.5) * ybin);
      const double zvel = globals::vmax - ((m + 0.5) * zbin);

      vgrid[n][m].yvel = yvel;
      vgrid[n][m].zvel = zvel;

      reserve_resize(vgrid[n][m].flux, grid_nwavelengthranges);

      for (int wlbin = 0; wlbin < grid_nwavelengthranges; wlbin++) {
        vgrid[n][m].flux[wlbin].assign(nobsdirections, StokesParams{.I = 0., .Q = 0., .U = 0.});
      }
    }
  }
}

// full_precision selects the round-trip exact format for the restart files (see write_vspecpol)
void write_vpkt_grid(const std::string& filename, const bool full_precision) {
  auto vpkt_grid_file = full_precision ? open_uncompressed_output_file(filename) : open_output_file(filename);

  for (int obsdirindex = 0; obsdirindex < nobsdirections; obsdirindex++) {
    for (int wlbin = 0; wlbin < grid_nwavelengthranges; wlbin++) {
      for (int n = 0; n < VGRID_NY; n++) {
        for (int m = 0; m < VGRID_NZ; m++) {
          const auto& flux = vgrid[n][m].flux[wlbin][obsdirindex];
          if (full_precision) {
            std::println(vpkt_grid_file, "{:.17g} {:.17g} {:.17g} {:.17g} {:.17g}", vgrid[n][m].yvel, vgrid[n][m].zvel,
                         flux.I, flux.Q, flux.U);
          } else {
            std::println(vpkt_grid_file, "{:g} {:g} {:g} {:g} {:g}", vgrid[n][m].yvel, vgrid[n][m].zvel, flux.I, flux.Q,
                         flux.U);
          }
        }
      }
    }
  }
  vpkt_grid_file.close();
  if (vpkt_grid_file.fail()) {
    fatal_crash("Could not write or close {}.", filename);
  }
}

void read_vpkt_grid(const int my_rank, const int nts) {
  const std::string filename = std::format("vpkt_grid_{:04d}_ts{}.tmp", my_rank, nts);
  printlnlog("Reading {}", filename);
  auto vpkt_grid_file = istream_required(filename);
  std::string line;

  for (int obsdirindex = 0; obsdirindex < nobsdirections; obsdirindex++) {
    for (int wlbin = 0; wlbin < grid_nwavelengthranges; wlbin++) {
      for (int n = 0; n < VGRID_NY; n++) {
        for (int m = 0; m < VGRID_NZ; m++) {
          assert_always(get_noncommentline(vpkt_grid_file, line));
          std::string_view remainder{line};
          auto& flux = vgrid[n][m].flux[wlbin][obsdirindex];
          assert_always(parse_next_token(remainder, vgrid[n][m].yvel) &&
                        parse_next_token(remainder, vgrid[n][m].zvel) && parse_next_token(remainder, flux.I) &&
                        parse_next_token(remainder, flux.Q) && parse_next_token(remainder, flux.U));
        }
      }
    }
  }
}

}  // anonymous namespace

void remove_temp_vpkt_file(const int nts, const int my_rank) {
  const std::array filenames{
      std::format("vspecpol_{:04d}_ts{}.tmp", my_rank, nts),
      std::format("vpkt_grid_{:04d}_ts{}.tmp", my_rank, nts),
      std::format("vpackets_{:04d}_ts{}.tmp", my_rank, nts),
  };

  for (const auto& filename : filenames) {
    // these temp files are not needed again, so deletion failures are ignored (the error_code
    // overload of remove() reports the failure here instead of throwing)
    std::error_code remove_error;
    if (std::filesystem::remove(filename, remove_error)) {
      printlnlog("Deleted {}", filename);
    }
  }
}

// read the virtual packet configuration from vpkt.txt: the observer directions, wavelength
// ranges, arrival-time window, and the optical-depth and cell-selection limits
void read_vpktparameterfile() {
  auto input_file = istream_required("vpkt.txt");

  assert_always(static_cast<bool>(input_file >> nobsdirections));
  if (nobsdirections < 1) {
    fatal_crash("vpkt.txt has {} observer directions, but it must have at least one", nobsdirections);
  }

  printlnlog("vpkt.txt: nobsdirections {}", nobsdirections);

  // cos(theta) of each observer direction
  std::vector<double> obsdirs_costheta(nobsdirections);
  for (int i = 0; i < nobsdirections; i++) {
    assert_always(static_cast<bool>(input_file >> obsdirs_costheta[i]));

    if (!(fabs(obsdirs_costheta[i]) <= 1)) {
      fatal_crash("vpkt.txt observer direction {} has costheta {:g}, which is outside [-1, 1]", i, obsdirs_costheta[i]);
    }
  }

  // phi to the observer (degrees). A list in the case of many observers
  obsdirs.resize(nobsdirections);
  obsdirs_meridian.resize(nobsdirections);
  for (int i = 0; i < nobsdirections; i++) {
    double phi_degrees = 0.;
    assert_always(static_cast<bool>(input_file >> phi_degrees));
    const double phi = phi_degrees * PI / 180.;
    if (!std::isfinite(phi)) {
      fatal_crash("vpkt.txt observer direction {} has phi {:g} degrees, which is not a finite number", i, phi_degrees);
    }
    const auto [obsdir, ref1, ref2] = dir_and_meridian_of_theta_phi(obsdirs_costheta[i], phi);
    obsdirs[i] = obsdir;
    obsdirs_meridian[i] = {ref1, ref2};
    const double theta_degrees = std::acos(obsdirs_costheta[i]) / PI * 180.;

    printlnlog(
        "vpkt.txt:   direction {}: theta {:.1f} [degrees] (costheta {:g}), phi {:.1f} [degrees] ({:g} [radians])", i,
        theta_degrees, obsdirs_costheta[i], phi_degrees, phi);
  }

  // Nspectra opacity choices (i.e. Nspectra spectra for each observer)
  int nspectra_customlist_flag = 0;
  assert_always(static_cast<bool>(input_file >> nspectra_customlist_flag));

  if (nspectra_customlist_flag != 1) {
    nspectraperobsdir = 1;
    opacityexclusions.resize(nspectraperobsdir, 0);
  } else {
    assert_always(static_cast<bool>(input_file >> nspectraperobsdir));
    if (nspectraperobsdir < 1) {
      fatal_crash("vpkt.txt has {} spectra per observer, but it must have at least one", nspectraperobsdir);
    }
    opacityexclusions.resize(nspectraperobsdir, 0);

    for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
      assert_always(static_cast<bool>(input_file >> opacityexclusions[opacchoiceindex]));
      if (opacityexclusions[opacchoiceindex] < -4) {
        fatal_crash("vpkt.txt spectrum {} has the opacity exclusion {}, but the value must be -4 or more",
                    opacchoiceindex, opacityexclusions[opacchoiceindex]);
      }

      // The first number should be equal to zero!
      assert_always(opacityexclusions[0] == 0);  // The first spectrum should allow for all opacities (exclude[i]=0)
      assert_always(opacityexclusions[opacchoiceindex] <= 0 ||
                    !VPKT_USE_BINNED_OPACITIES);  // the binned opacities include all elements, so a spectrum
                                                  // cannot exclude elements
    }
  }

  printlnlog("vpkt.txt: Nspectra {} per observer", nspectraperobsdir);

  if constexpr (VPKT_USE_BINNED_OPACITIES && BINNED_OPACITY_LINE_WEIGHT != BinnedOpacityLineWeight::LINEBINNED) {
    printlnlog("[warning] VPKT_USE_BINNED_OPACITIES uses a BINNED_OPACITY_LINE_WEIGHT other than LINEBINNED.");
    printlnlog(
        "[warning]   A vpkt that crosses a line with the Sobolev optical depth tau has the transmission exp(-tau).");
    printlnlog(
        "[warning]   The LINEBINNED weight is tau. The optical depth of a bin that the vpkt fully crosses is then the "
        "sum of the tau of its lines, nearly the same as with the line-by-line opacities.");
    if constexpr (BINNED_OPACITY_LINE_WEIGHT == BinnedOpacityLineWeight::EXPANSION) {
      printlnlog(
          "[warning]   The EXPANSION weight 1 - exp(-tau) is smaller than tau for each line, with a maximum of 1.");
      printlnlog(
          "[warning]   The vpkt spectra then have too little absorption in all lines, and most in the lines with "
          "tau > 1, e.g. in the P Cygni absorption troughs.");
    } else {
      printlnlog("[warning]   The LINEBINNEDCAPPED weight min(LINE_BINNED_CAPPED_TAU_MAX, tau) has a maximum of {}.",
                 LINE_BINNED_CAPPED_TAU_MAX);
      printlnlog(
          "[warning]   The vpkt spectra then have too little absorption in the lines with a tau above that maximum, "
          "e.g. in the P Cygni absorption troughs.");
    }
    if constexpr (expopac_linebinned_weights_permitted) {
      printlnlog("[warning]   Use LINEBINNED for vpkts.");
    } else {
      printlnlog(
          "[warning]   LINEBINNED needs an RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY of zero or no value, because the "
          "thermal emission uses the same bin weights.");
    }
  }

  // Arrival time window: a leading 1 restricts vpkts to the [tmin, tmax] (in days) that follow on the same
  // line, otherwise the compile-time VSPEC_TIMEMIN/VSPEC_TIMEMAX are used and the two values are ignored.
  int override_tminmax = 0;
  double vspec_tmin_in_days = 0.;
  double vspec_tmax_in_days = 0.;
  assert_always(static_cast<bool>(input_file >> override_tminmax >> vspec_tmin_in_days >> vspec_tmax_in_days));

  printlnlog("vpkt: compiled with VSPEC_TIMEMIN {:.1f} [d] VSPEC_TIMEMAX {:.1f} [d] VSPEC_TIMEBINS {}",
             VSPEC_TIMEMIN / DAY, VSPEC_TIMEMAX / DAY, VSPEC_TIMEBINS);
  if (override_tminmax == 1) {
    vspec_timemin_input = vspec_tmin_in_days * DAY;
    vspec_timemax_input = vspec_tmax_in_days * DAY;
    printlnlog("vpkt.txt: VSPEC_TIMEMIN_input {:.1f} [d], VSPEC_TIMEMAX_input {:.1f} [d]", vspec_timemin_input / DAY,
               vspec_timemax_input / DAY);
  } else {
    vspec_timemin_input = VSPEC_TIMEMIN;
    vspec_timemax_input = VSPEC_TIMEMAX;
    printlnlog(
        "vpkt.txt: VSPEC_TIMEMIN_input {:.1f} [d], VSPEC_TIMEMAX_input {:.1f} [d] (inherited from VSPEC_TIMEMIN and "
        "VSPEC_TIMEMAX)",
        vspec_timemin_input / DAY, vspec_timemax_input / DAY);
  }

  const std::string_view vspec_time_window_source =
      (override_tminmax == 1) ? "vpkt.txt" : "VSPEC_TIMEMIN and VSPEC_TIMEMAX";
  if (!(vspec_timemin_input < vspec_timemax_input)) {
    fatal_crash("the arrival time window [{:g}, {:g}] [d] of {} is empty", vspec_timemin_input / DAY,
                vspec_timemax_input / DAY, vspec_time_window_source);
  }
  const double vspec_timemin_allowed = std::max(VSPEC_TIMEMIN, globals::tmin);
  const double vspec_timemax_allowed = std::min(VSPEC_TIMEMAX, globals::tmax);
  if (vspec_timemin_input < vspec_timemin_allowed || vspec_timemax_input > vspec_timemax_allowed) {
    fatal_crash(
        "the arrival time window [{:g}, {:g}] [d] of {} must be inside [max(VSPEC_TIMEMIN, tmin), min(VSPEC_TIMEMAX, "
        "tmax)] = [{:g}, {:g}] [d]",
        vspec_timemin_input / DAY, vspec_timemax_input / DAY, vspec_time_window_source, vspec_timemin_allowed / DAY,
        vspec_timemax_allowed / DAY);
  }

  // Wavelength windows: a leading 1 selects custom ranges, followed by the number of ranges and then that
  // many (lambda_min, lambda_max) pairs in Angstroms. Otherwise a single range spanning the compile-time
  // VSPEC_NUMIN to VSPEC_NUMAX is used.
  int flag_custom_freq_ranges = 0;
  assert_always(static_cast<bool>(input_file >> flag_custom_freq_ranges));

  printlnlog("vpkt: compiled with VSPEC_NUBINS {}", VSPEC_NUBINS);
  assert_always(VSPEC_NUMAX > VSPEC_NUMIN);
  printlnlog("vpkt: compiled with VSPEC_NUMAX {:g} [Hz] lambda_min {:g} [Angstroms]", VSPEC_NUMAX,
             1e8 * CLIGHT / VSPEC_NUMAX);
  printlnlog("vpkt: compiled with VSPEC_NUMIN {:g} [Hz] lambda_max {:g} [Angstroms]", VSPEC_NUMIN,
             1e8 * CLIGHT / VSPEC_NUMIN);

  if (flag_custom_freq_ranges == 1) {
    assert_always(static_cast<bool>(input_file >> nwavelengthranges));
    if (nwavelengthranges < 1) {
      fatal_crash("vpkt.txt has {} wavelength ranges, but it must have at least one", nwavelengthranges);
    }
    vspec_numin_input.resize(nwavelengthranges, 0.);
    vspec_numax_input.resize(nwavelengthranges, 0.);

    printlnlog("vpkt.txt: Nrange {} frequency intervals per spectrum per observer", nwavelengthranges);

    for (int i = 0; i < nwavelengthranges; i++) {
      double lmin_vspec_input = 0.;
      double lmax_vspec_input = 0.;
      assert_always(static_cast<bool>(input_file >> lmin_vspec_input >> lmax_vspec_input));
      const bool is_valid_range = 0. < lmin_vspec_input && lmin_vspec_input < lmax_vspec_input;
      if (!is_valid_range) {
        fatal_crash("vpkt.txt wavelength range {} [{:g}, {:g}] [Angstroms] must have 0 < lambda_min < lambda_max", i,
                    lmin_vspec_input, lmax_vspec_input);
      }

      vspec_numin_input[i] = CLIGHT / (lmax_vspec_input * 1e-8);
      vspec_numax_input[i] = CLIGHT / (lmin_vspec_input * 1e-8);

      assert_always(vspec_numin_input[i] >= VSPEC_NUMIN);
      assert_always(vspec_numax_input[i] <= VSPEC_NUMAX);
    }
  } else {
    nwavelengthranges = 1;

    vspec_numin_input.push_back(VSPEC_NUMIN);
    vspec_numax_input.push_back(VSPEC_NUMAX);

    printlnlog("vpkt.txt: Nrange 1 frequency interval (inherited from VSPEC_NUMIN and VSPEC_NUMAX)");
  }

  for (int i = 0; i < nwavelengthranges; i++) {
    printlnlog("vpkt.txt:   range {} lambda [{:g}, {:g}] [Angstroms]", i, 1e8 * CLIGHT / vspec_numax_input[i],
               1e8 * CLIGHT / vspec_numin_input[i]);
  }

  // Thick-cell threshold: a leading 1 overrides optical_depth_is_thick_vpkt with the value that follows,
  // otherwise the global optical_depth_is_thick is inherited. vpkts are not created in cells above it.
  int override_thickcell_tau = 0;
  assert_always(static_cast<bool>(input_file >> override_thickcell_tau >> optical_depth_is_thick_vpkt));

  if (override_thickcell_tau == 1) {
    printlnlog("vpkt.txt: optical_depth_is_thick_vpkt {:g}", optical_depth_is_thick_vpkt);
  } else {
    optical_depth_is_thick_vpkt = globals::optical_depth_is_thick;
    printlnlog("vpkt.txt: optical_depth_is_thick_vpkt {:g} (inherited from optical_depth_is_thick)",
               optical_depth_is_thick_vpkt);
  }
  // with a limit of zero, no cell sends a virtual packet
  if (!(optical_depth_is_thick_vpkt > 0.)) {
    fatal_crash(
        "optical_depth_is_thick_vpkt is {:g}, but it must be more than zero. Give a positive value with the flag 1 in "
        "vpkt.txt if grey_optical_depth_threshold of input.toml is zero.",
        optical_depth_is_thick_vpkt);
  }

  // Maximum optical depth: a vpkt is discarded once it exceeds tau_max_vpkt in every opacity setup
  assert_always(static_cast<bool>(input_file >> tau_max_vpkt));
  if (!(tau_max_vpkt > 0.)) {
    fatal_crash("vpkt.txt tau_max_vpkt {:g} must be more than zero", tau_max_vpkt);
  }
  printlnlog("vpkt.txt: tau_max_vpkt {:g}", tau_max_vpkt);

  // Produce velocity grid map if =1
  int in_vgrid_on = 0;
  assert_always(static_cast<bool>(input_file >> in_vgrid_on));
  vgrid_on = in_vgrid_on != 0;
  printlnlog("vpkt.txt: velocity grid map {}", vgrid_on ? "ENABLED" : "DISABLED");

  if (vgrid_on) {
    double tmin_grid_in_days{NAN};
    double tmax_grid_in_days{NAN};
    // Specify time range for velocity grid map
    assert_always(static_cast<bool>(input_file >> tmin_grid_in_days >> tmax_grid_in_days));
    tmin_grid = tmin_grid_in_days * DAY;
    tmax_grid = tmax_grid_in_days * DAY;
    if (!(tmin_grid < tmax_grid)) {
      fatal_crash("vpkt.txt velocity grid time range [{:g}, {:g}] [d] is empty", tmin_grid_in_days, tmax_grid_in_days);
    }

    printlnlog("vpkt.txt: velocity grid time range tmin_grid {:g} [d] tmax_grid {:g} [d]", tmin_grid / DAY,
               tmax_grid / DAY);

    // trace_vpkts() traces a virtual packet only inside the time window and the wavelength ranges of the
    // spectra. A part of the velocity grid map outside them would get no packets, or only the packets that
    // VPKT_WRITE_CONTRIBS selects by their absorption frequency.
    if (tmin_grid < vspec_timemin_input || tmax_grid > vspec_timemax_input) {
      fatal_crash(
          "vpkt.txt velocity grid time range [{:g}, {:g}] [d] must be inside the time window [{:g}, {:g}] [d] of the "
          "virtual packet spectra",
          tmin_grid / DAY, tmax_grid / DAY, vspec_timemin_input / DAY, vspec_timemax_input / DAY);
    }

    // Velocity grid map wavelength ranges: the number of intervals, then that many
    // (lambda_min, lambda_max) pairs in Angstroms
    assert_always(static_cast<bool>(input_file >> grid_nwavelengthranges));
    if (grid_nwavelengthranges < 1) {
      fatal_crash("vpkt.txt has {} velocity grid wavelength ranges, but it must have at least one",
                  grid_nwavelengthranges);
    }

    printlnlog("vpkt.txt: velocity grid frequency intervals {}", grid_nwavelengthranges);

    nu_grid_max.resize(grid_nwavelengthranges, 0.);
    nu_grid_min.resize(grid_nwavelengthranges, 0.);
    for (int i = 0; i < grid_nwavelengthranges; i++) {
      double range_lambda_min = 0.;
      double range_lambda_max = 0.;
      assert_always(static_cast<bool>(input_file >> range_lambda_min >> range_lambda_max));
      const bool is_valid_range = 0. < range_lambda_min && range_lambda_min < range_lambda_max;
      if (!is_valid_range) {
        fatal_crash(
            "vpkt.txt velocity grid wavelength range {} [{:g}, {:g}] [Angstroms] must have 0 < lambda_min < lambda_max",
            i, range_lambda_min, range_lambda_max);
      }

      nu_grid_max[i] = CLIGHT / (range_lambda_min * 1e-8);
      nu_grid_min[i] = CLIGHT / (range_lambda_max * 1e-8);

      if (!nu_interval_is_in_spectrum_ranges(nu_grid_min[i], nu_grid_max[i])) {
        fatal_crash(
            "vpkt.txt velocity grid wavelength range {} [{:g}, {:g}] [Angstroms] must be inside the wavelength ranges "
            "of the virtual packet spectra",
            i, range_lambda_min, range_lambda_max);
      }

      printlnlog("vpkt.txt:   velgrid range {} lambda [{:g}, {:g}] [Angstroms]", i, 1e8 * CLIGHT / nu_grid_max[i],
                 1e8 * CLIGHT / nu_grid_min[i]);
    }
  }
}

void write_timestep(const int nts, const bool is_final) {
  if constexpr (!VPKT_ON) {
    return;
  }
  const int my_rank = globals::my_rank;
  // write specpol of the virtual packets
  const auto filename_vspecpol = is_final ? std::format("vspecpol/vspecpol_{:04d}.out", my_rank)
                                          : std::format("vspecpol_{:04d}_ts{}.tmp", my_rank, nts);
  write_vspecpol(filename_vspecpol, !is_final);

  if (vgrid_on) {
    const auto filename_vpktgrid = is_final ? std::format("vpkt_grid/vpkt_grid_{:04d}.out", my_rank)
                                            : std::format("vpkt_grid_{:04d}_ts{}.tmp", my_rank, nts);
    printlnlog("Writing vpkt grid file {}", filename_vpktgrid);
    write_vpkt_grid(filename_vpktgrid, !is_final);
  }

  if constexpr (VPKT_WRITE_CONTRIBS) {
    vpkt_contrib_file.close();
    const auto filename_source = std::format("vpackets_{:04d}_ts{}.tmp", my_rank, is_final ? nts + 1 : nts);
    if (vpkt_contrib_file.fail()) {
      fatal_crash("Could not write or close {}.", filename_source);
    }
    const auto filename_dest = is_final ? std::format("vpackets/vpackets_{:04d}.out", my_rank)
                                        : std::format("vpackets_{:04d}_ts{}.tmp", my_rank, nts + 1);

    printlnlog("Copying {} to {}", filename_source, filename_dest);
    if (is_final) {
      // copy the content through the streams, because a build with libzstd compresses the final file
      const auto contribs_in = istream_required(filename_source);
      auto contribs_out = open_output_file(filename_dest);
      contribs_out << contribs_in.rdbuf();
      contribs_out.close();
      if (contribs_out.fail()) {
        fatal_crash("Could not write or close {}.", output_filepath(filename_dest));
      }
    } else {
      std::filesystem::copy_file(filename_source, filename_dest, std::filesystem::copy_options::overwrite_existing);
      vpkt_contrib_file = std::ofstream(filename_dest, std::ios::app);
      if (vpkt_contrib_file.fail()) {
        fatal_crash("Could not open {}.", filename_dest);
      }
    }
  }
}

void init(const int nts, const bool continued_from_saved) {
  if constexpr (!VPKT_ON) {
    return;
  }

  init_vspecpol();
  if (vgrid_on) {
    init_vpkt_grid();
  }

  if constexpr (VPKT_WRITE_CONTRIBS) {
    const auto filename = std::format("vpackets_{:04d}_ts{}.tmp", globals::my_rank, nts + 1);

    if (continued_from_saved) {
      const auto filename_prev =
          std::format("{}vpackets_{:04d}_ts{}.tmp", globals::path_to_modelfolder, globals::my_rank, nts);
      printlnlog("Copying {} to {}", filename_prev, filename);
      std::filesystem::copy_file(filename_prev, filename, std::filesystem::copy_options::overwrite_existing);
    } else {
      // Create new file with header line
      vpkt_contrib_file = std::ofstream(filename, std::ios::trunc);

      std::print(vpkt_contrib_file, "#emissiontype trueemissiontype absorption_type absorption_freq");

      for (int obsdirindex = 0; obsdirindex < nobsdirections; obsdirindex++) {
        std::print(vpkt_contrib_file, " dir{}_t_arrive_d dir{}_nu_rf", obsdirindex, obsdirindex);
        for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
          std::print(vpkt_contrib_file, " dir{}_e_rf_{}", obsdirindex, opacchoiceindex);
        }
      }

      std::println(vpkt_contrib_file, "");
      vpkt_contrib_file.close();
      if (vpkt_contrib_file.fail()) {
        fatal_crash("Could not write or close {}.", filename);
      }
    }

    // A failed open gives a stream that discards every contribution without an error.
    vpkt_contrib_file = std::ofstream(filename, std::ios::app);
    if (vpkt_contrib_file.fail()) {
      fatal_crash("Could not open {}.", filename);
    }
  }

  if (continued_from_saved) {
    // a resumed run reads the accumulated spectra from the temporary files

    read_vspecpol(globals::my_rank, nts);

    if (vgrid_on) {
      read_vpkt_grid(globals::my_rank, nts);
    }
  }
}

auto trace_vpkts(const Packet& pkt, const enum packet_type type_before_rpkt) -> void {
  assert_testmodeonly(VPKT_ON);

  // Cut on vpkts
  const auto nonemptymgi = grid::get_propcell_nonemptymgi(pkt.cellindex);

  if (grid::thick_allcells[nonemptymgi] != grid::CellThickness::THIN) {
    return;
  }

  THREADLOCALONHOST std::string vpkt_contrib_row;
  vpkt_contrib_row.clear();

  bool any_dir_escaped = false;
  for (int obsdirindex = 0; obsdirindex < nobsdirections; obsdirindex++) {
    // loop over different observer directions

    const auto& obsdir = obsdirs[obsdirindex];

    const double t_arrive = pkt.prop_time - (dot(pkt.pos, obsdir) / CLIGHT_PROP);

    bool dir_escaped = false;
    if (t_arrive > vspec_timemin_input && t_arrive < vspec_timemax_input) {
      // time selection

      const double doppler = calculate_doppler_nucmf_on_nurf(pkt.pos, obsdir, pkt.prop_time);
      const double nu_rf = pkt.nu_cmf / doppler;
      const double e_rf = pkt.e_cmf / doppler;

      // trace the vpkt if its frequency is in a spectrum range of this observer. The absorption frequency also
      // counts when the contribution file needs it (VPKT_WRITE_CONTRIBS).
      if (nu_rf_is_in_spectrum_range(nu_rf) ||
          (VPKT_WRITE_CONTRIBS && nu_rf_is_in_spectrum_range(pkt.absorptionfreq))) {
        dir_escaped = trace_vpkt_direction(pkt, t_arrive, nu_rf, e_rf, obsdirindex, type_before_rpkt, vpkt_contrib_row);
      }
    }

    if (dir_escaped) {
      any_dir_escaped = true;
    } else if constexpr (VPKT_WRITE_CONTRIBS) {
      vpkt_contrib_row += " -1. -1.";  // t_arrive_d nu_rf
      for (int opacchoiceindex = 0; opacchoiceindex < nspectraperobsdir; opacchoiceindex++) {
        vpkt_contrib_row += " 0.";  // e_rf_diri_j
      }
    }
  }
  if (VPKT_WRITE_CONTRIBS && any_dir_escaped) {
    // serialise writes so that rows from concurrent threads cannot interleave
    [[maybe_unused]] const ScopedMutex lock{vpkt_contrib_file_mutex};
    std::println(vpkt_contrib_file, "{} {} {} {:g}{}", pkt.emissiontype, pkt.trueemissiontype, pkt.absorptiontype,
                 pkt.absorptionfreq, vpkt_contrib_row);
  }
}
}  // namespace vpkt
