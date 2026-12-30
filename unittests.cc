// Unit tests for the numeric helpers and for some physics functions. main() lists the tests. Build and run with:
//   make unittests && ./unittests
// The tests only cover functions with header-visible definitions or external linkage, and a non-zero exit code
// means at least one check failed. The zstd tests and the gas state tests write their files in a temporary folder
// and remove it. The gas state tests are last, because they start MPI and fill the global arrays of sn3d.
// (Compile-time checks of the constexpr helpers live in static_asserts next to their definitions.)

#include <unistd.h>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <ios>
#include <iterator>
#include <limits>
#include <numbers>
#include <optional>
#include <ostream>
#include <print>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <utility>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>
#pragma clang unsafe_buffer_usage end

#ifdef USE_ZSTD
#pragma clang unsafe_buffer_usage begin
#include <zstd.h>
#pragma clang unsafe_buffer_usage end
#endif

#include "anderson.h"
#include "artisoptions.h"
#include "atomic.h"
#include "chargetransfer.h"
#include "constants.h"
#include "decay.h"
#include "gammapkt.h"
#include "globals.h"
#include "grid.h"
#include "grid_internal.h"
#include "input.h"
#include "inputfilestream.h"
#include "integrator.h"
#include "kpkt.h"
#include "ltepop.h"
#include "macroatom.h"
#include "mpi_logging.h"
#include "nltepop.h"
#include "nonthermal.h"
#include "outputfilestream.h"
#include "packet.h"
#include "radfield.h"
#include "random.h"
#include "ratecoeff.h"
#include "rpkt.h"
#include "sn3d.h"
#include "spectrum_lightcurve.h"
#include "thermalbalance.h"
#include "toms748.h"
#include "vectors.h"

namespace {

int checks_total = 0;
int checks_failed = 0;

void check(const bool pass, const std::string_view description) {
  checks_total++;
  if (!pass) {
    checks_failed++;
    std::println("  FAIL: {}", description);
  }
}

void check_close(const double a, const double b, const double reltol, const std::string_view description) {
  const bool pass = std::isfinite(a) && std::isfinite(b) &&
                    ((a == b) || (std::abs(a - b) <= (reltol * std::max(std::abs(a), std::abs(b)))));
  if (!pass) {
    std::println("  values: {:.15g} vs {:.15g} (reltol {:g})", a, b, reltol);
  }
  check(pass, description);
}

// check that the count of each of a set of equally likely outcomes agrees with ntrials / counts.size() to within six
// standard deviations of the binomial distribution
void check_counts_of_equally_likely_outcomes(const std::span<const int> counts, const int ntrials,
                                             const std::string_view description) {
  const auto noutcomes = static_cast<double>(counts.size());
  const double expected_count = static_cast<double>(ntrials) / noutcomes;
  const double six_sigma = 6. * std::sqrt(expected_count * (1. - (1. / noutcomes)));
  const auto [min_count, max_count] = std::ranges::minmax(counts);
  check(std::abs(min_count - expected_count) < six_sigma && std::abs(max_count - expected_count) < six_sigma,
        description);
}

void test_binindex_helpers() {
  std::println("bin index and log-grid helpers...");
  const double minvalue = 1e14;
  const double dlog = 0.05;
  const ptrdiff_t nbins = 100;
  bool all_midpoints_match = true;
  bool edges_are_contiguous = true;
  for (ptrdiff_t i = 0; i < nbins; i++) {
    const double edge_low = get_loggrid_edge(minvalue, dlog, static_cast<double>(i));
    const double edge_high = get_loggrid_edge(minvalue, dlog, static_cast<double>(i + 1));
    edges_are_contiguous = edges_are_contiguous && (edge_high > edge_low);
    const double midvalue = std::sqrt(edge_low * edge_high);
    all_midpoints_match = all_midpoints_match && (get_logbinindex(midvalue, minvalue, dlog, nbins) == i);
  }
  check(edges_are_contiguous, "get_loggrid_edge produces increasing bin edges");
  check(all_midpoints_match, "get_logbinindex returns the bin containing its geometric midpoint");

  check(get_logbinindex(minvalue / 10., minvalue, dlog, nbins) == 0, "get_logbinindex clamps below-range to bin 0");
  check(get_logbinindex(minvalue * 1e10, minvalue, dlog, nbins) == nbins - 1,
        "get_logbinindex clamps above-range to the last bin");
}

void test_range_chunks() {
  std::println("get_range_chunk / get_chunk_count...");
  rngstate_type rngstate{20260729};
  bool all_partitions_valid = true;
  for (int trial = 0; trial < 200; trial++) {
    const auto size = static_cast<ptrdiff_t>(rng_uniform(rngstate) * 10000);
    const auto nchunks = 1 + static_cast<ptrdiff_t>(rng_uniform(rngstate) * 32);
    ptrdiff_t expected_next_start = 0;
    ptrdiff_t maxchunksize = 0;
    ptrdiff_t minchunksize = size + 1;
    for (ptrdiff_t nchunk = 0; nchunk < nchunks; nchunk++) {
      const auto [nstart, nsize] = get_range_chunk(size, nchunks, nchunk);
      all_partitions_valid = all_partitions_valid && (nstart == expected_next_start) && (nsize >= 0);
      expected_next_start = nstart + nsize;
      maxchunksize = std::max(maxchunksize, nsize);
      minchunksize = std::min(minchunksize, nsize);
    }
    all_partitions_valid =
        all_partitions_valid && (expected_next_start == size) && ((maxchunksize - minchunksize) <= 1);
  }
  check(all_partitions_valid, "get_range_chunk contiguously partitions any range into nearly-equal chunks");

  constexpr auto largest_range = std::numeric_limits<ptrdiff_t>::max();
  constexpr auto single_chunk = get_range_chunk(largest_range, 1, 0);
  check(single_chunk == std::tuple{0Z, largest_range}, "One chunk can hold the largest range.");

  check(get_chunk_count(0, 5) == 0, "get_chunk_count of an empty range is zero");
  check(get_chunk_count(10, 5) == 2, "get_chunk_count with exact division");
  check(get_chunk_count(11, 5) == 3, "get_chunk_count rounds up");
}

void test_vector_geometry() {
  std::println("vector geometry and special relativity...");
  rngstate_type rngstate{81102};

  bool cross_orthogonal = true;
  bool lagrange_identity = true;
  for (int trial = 0; trial < 100; trial++) {
    const auto vec_a = get_rand_isotropic_unitvec(rngstate);
    const auto vec_b = vec_scale(get_rand_isotropic_unitvec(rngstate), 2.5);
    const auto crossprod = cross_prod(vec_a, vec_b);
    cross_orthogonal =
        cross_orthogonal && (std::abs(dot(crossprod, vec_a)) < 1e-12) && (std::abs(dot(crossprod, vec_b)) < 1e-12);
    // |a x b|^2 + (a.b)^2 = |a|^2 |b|^2
    const double lhs = dot(crossprod, crossprod) + pow2(dot(vec_a, vec_b));
    const double rhs = dot(vec_a, vec_a) * dot(vec_b, vec_b);
    lagrange_identity = lagrange_identity && (std::abs(lhs - rhs) <= (1e-12 * rhs));
  }
  check(cross_orthogonal, "cross product is orthogonal to both inputs");
  check(lagrange_identity, "cross and dot products satisfy Lagrange's identity");

  bool aberration_roundtrip = true;
  for (int trial = 0; trial < 100; trial++) {
    const auto dir_frame1 = get_rand_isotropic_unitvec(rngstate);
    const auto vel_dir = get_rand_isotropic_unitvec(rngstate);
    const auto vel = vec_scale(vel_dir, rng_uniform(rngstate) * 0.3 * CLIGHT);
    const auto dir_frame2 = angle_ab(dir_frame1, vel);
    const auto dir_frame1_roundtrip = angle_ab(dir_frame2, vec_scale(vel, -1.));
    for (int d = 0; d < 3; d++) {
      aberration_roundtrip = aberration_roundtrip && (std::abs(dir_frame1_roundtrip[d] - dir_frame1[d]) < 1e-12);
    }
  }
  check(aberration_roundtrip, "angle_ab aberration with -v inverts aberration with +v");

  constexpr double beta = 0.2;
  constexpr Vec3d transverse_ray{1., 0., 0.};
  constexpr Vec3d velocity{0., 0., beta * CLIGHT};
  for (const auto& dir :
       {angle_ab(transverse_ray, velocity), std::get<0>(frame_transform(transverse_ray, 0.3, 0.2, velocity))}) {
    check_close(dir[0], std::sqrt(1. - pow2(beta)), 1e-14, "the transverse ray has an x component of 1 / gamma");
    check(dir[1] == 0., "the transverse ray stays in the xz plane");
    check_close(dir[2], -beta, 1e-14, "the transverse ray has a z component of -v / c");
  }

  // a packet that moves radially outwards sees the longitudinal Doppler factor of the homologous flow
  const auto dir_rf = vec_norm(Vec3d{0.3, -0.1, 0.9});
  const double prop_time = 10. * DAY;
  const auto doppler_radial = [](const double v_over_c) {
    return USE_RELATIVISTIC_DOPPLER_SHIFT ? std::sqrt((1. - v_over_c) / (1. + v_over_c)) : 1. - v_over_c;
  };
  check_close(calculate_doppler_nucmf_on_nurf(vec_scale(dir_rf, beta * CLIGHT * prop_time), dir_rf, prop_time),
              doppler_radial(beta), 1e-14, "calculate_doppler_nucmf_on_nurf gives the longitudinal Doppler factor");

  // moving a packet must preserve the frame-invariant ratio e_cmf / nu_cmf = e_rf / nu_rf
  // (an outward-moving packet, so that the monotonic-nu_cmf clamp in move_pkt_withtime stays inactive)
  auto pos = vec_scale(dir_rf, 2.0e14);
  double t_current = prop_time;
  const double nu_rf = 3e15;
  const double e_rf = 4e-12;
  const double dopplerfactor = calculate_doppler_nucmf_on_nurf(pos, dir_rf, t_current);
  double nu_cmf = nu_rf * dopplerfactor;
  double e_cmf = e_rf * dopplerfactor;
  move_pkt_withtime(pos, dir_rf, t_current, nu_rf, nu_cmf, e_rf, e_cmf, 3.0e13);
  const double expected_time = prop_time + (3.0e13 / CLIGHT_PROP);
  const double expected_doppler = doppler_radial(2.3e14 / (expected_time * CLIGHT));
  check_close(vec_len(pos), 2.3e14, 1e-14, "the packet reaches the expected radius");
  check_close(t_current, expected_time, 1e-14, "the packet travels at CLIGHT_PROP");
  check_close(nu_cmf, nu_rf * expected_doppler, 1e-14, "the final velocity gives the packet frequency");
  check_close(e_cmf, e_rf * expected_doppler, 1e-14, "the final velocity gives the packet energy");
  check_close(e_cmf / nu_cmf, e_rf / nu_rf, 1e-12, "move_pkt_withtime preserves e_cmf / nu_cmf = e_rf / nu_rf");
}

auto get_pos_on_path(const Vec3d& pos, const Vec3d& dir, const double distance) -> Vec3d {
  return {pos[0] + (distance * dir[0]), pos[1] + (distance * dir[1]), pos[2] + (distance * dir[2])};
}

auto crossing_distance_agrees(const double distance, const double expected_distance, const double tolerance) -> bool {
  return std::isfinite(distance) &&
         ((expected_distance < 0.) ? distance < 0.
                                   : std::abs(distance - expected_distance) <= tolerance * (1. + expected_distance));
}

void test_expanding_shell_intersection() {
  std::println("expanding shell intersections...");
  // The units give the shell radius 1 and the shell speed 1 at the start time 1, unless a check gives other values.
  const auto pos_outside_shell = std::array{1.01, 0.};
  const auto inward_dir = std::array{-1., 0.};
  const auto outward_dir = std::array{1., 0.};

  // An inward packet at x = 1.01 meets the shell at 1.01 - d = 1 + d / packet_speed. The packet speed is equal to,
  // slightly different from, or very different from the shell speed. Equal speeds give a linear equation (a = 0).
  for (const double packet_speed_minus_shell_speed :
       {0., -1e-14, 1e-14, -1e-12, 1e-12, -1e-10, 1e-10, -1e-7, 1e-7, -0.5, 1.}) {
    const double packet_speed = 1. + packet_speed_minus_shell_speed;
    const double distance_to_crossing = grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(
        pos_outside_shell, inward_dir, packet_speed, 1., 1.);
    const double expected_distance = (pos_outside_shell[0] - 1.) / (1. + (1. / packet_speed));
    check_close(distance_to_crossing, expected_distance, 1e-12,
                "the inward packet meets the inner shell at the analytic distance");
  }
  check(
      grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(std::array{0.99, 0.}, outward_dir, 1., 1., 1.) < 0.,
      "an outward packet cannot overtake an outer shell with the same speed");
  check(grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(std::array{1., 0.}, outward_dir, 1., 1., 1.) < 0.,
        "a packet that moves with the shell has no crossing");
  // With packet speed 0.5, the shell (radius 1 + 2 d) overtakes the outward packet (x = 1.01 + d) at d = 0.01.
  check_close(
      grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(pos_outside_shell, outward_dir, 0.5, 1., 1.),
      pos_outside_shell[0] - 1., 1e-12, "a faster inner shell overtakes an outward packet");
  // From the centre with speed 2, the packet (r = d) leaves the sphere (radius 1 + d / 2) at d = 2.
  check_close(
      grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(Vec3d{0., 0., 0.}, Vec3d{1., 0., 0.}, 2., 1., 1.),
      2., 1e-12, "a packet from the centre leaves the sphere at the analytic distance");

  // A shell faster than the packet gives a < 0, e.g. a cylindrical radius when the packet moves mostly along z.
  // With packet speed 0.5, the inner shell has radius 1 + 2 d and the packet starts at x = 1.5.
  const auto pos_between_shells = std::array{1.5, 0.};
  check_close(
      grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(pos_between_shells, outward_dir, 0.5, 1., 1.), 0.5,
      1e-12, "a faster inner shell overtakes an outward packet (1.5 + d = 1 + 2 d)");
  check_close(
      grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(pos_between_shells, inward_dir, 0.5, 1., 1.),
      1. / 6., 1e-12, "a faster inner shell overtakes an inward packet (1.5 - d = 1 + 2 d)");
  check(
      grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(pos_between_shells, outward_dir, 0.5, 2., 1.) < 0.,
      "a packet cannot leave an outer shell that is faster than the packet");
  // A packet at (0, 2) with speed 2 along x passes outside the inner shell: a = 0.75, b = -1, c = 3, discriminant -8.
  check(grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(std::array{0., 2.}, outward_dir, 2., 1., 1.) < 0.,
        "a packet that passes outside the inner shell has no crossing");

  // Rounding puts a packet at the shell on the other side of it.
  const auto pos_just_outside_shell = std::array{1. + 1e-15, 0.};
  const auto pos_just_inside_shell = std::array{1. - 1e-15, 0.};
  check(grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(pos_just_outside_shell, outward_dir, 2., 1.,
                                                                      1.) == 0.,
        "an outward packet that is past the outer shell by rounding leaves its cell at once");
  check(grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(pos_just_inside_shell, inward_dir, 2., 1., 1.) ==
            0.,
        "an inward packet that is past the inner shell by rounding leaves its cell at once");
  check(grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(pos_just_outside_shell, outward_dir, 2., 1., 1.) <
                0. &&
            grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(pos_just_inside_shell, outward_dir, 2., 1.,
                                                                          1.) < 0.,
        "an outward packet that is faster than the shell does not go back through it");
  // With speed 2, the radial speed of the packet is equal to the shell speed. The radial speed then increases.
  const auto dir_60_degrees_from_radial = std::array{0.5, std::sqrt(0.75)};
  check(grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(std::array{1., 0.}, dir_60_degrees_from_radial,
                                                                      2., 1., 1.) == 0. &&
            grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(std::array{1., 0.},
                                                                          dir_60_degrees_from_radial, 2., 1., 1.) < 0.,
        "a packet at the shell with the radial speed of the shell goes outward");
  // With speed 2 (a = 0.75), the path goes into the shell to the relative depth b^2 / 6 and leaves it at d = -b / a.
  // Only a depth above the rounding limit gives a zero step in the outer cell. The inner cell always gives d > 0.
  const auto dir_into_shell_below_rounding_limit = std::array{0.5 - 4e-8, std::sqrt(1. - pow2(0.5 - 4e-8))};
  const auto dir_into_shell_above_rounding_limit = std::array{0.5 - 1e-7, std::sqrt(1. - pow2(0.5 - 1e-7))};
  check(grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(
            std::array{1., 0.}, dir_into_shell_below_rounding_limit, 2., 1., 1.) < 0. &&
            grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(
                std::array{1., 0.}, dir_into_shell_above_rounding_limit, 2., 1., 1.) == 0.,
        "a path into the inner shell gives a zero step only if it goes deeper than the rounding limit");
  check_close(grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(
                  std::array{1., 0.}, dir_into_shell_below_rounding_limit, 2., 1., 1.),
              8e-8 / 0.75, 1e-6, "a shallow path leaves the shell at the analytic distance");
  check_close(grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(
                  std::array{1., 0.}, dir_into_shell_above_rounding_limit, 2., 1., 1.),
              2e-7 / 0.75, 1e-6, "a deeper path leaves the shell at the analytic distance");
  // The shell overtakes a slower packet, and the packet then stays inside it.
  for (const double packet_speed_minus_shell_speed : {-1e-12, -1e-8, -4e-8, -1e-4, -0.5}) {
    const double packet_speed = 1. + packet_speed_minus_shell_speed;
    check(grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(std::array{1., 0.}, outward_dir, packet_speed,
                                                                        1., 1.) == 0. &&
              grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(std::array{1., 0.}, outward_dir,
                                                                            packet_speed, 1., 1.) < 0.,
          "an outward packet at the shell that is slower than the shell goes into it and stays inside");
  }

  // Compare random paths with a reference that calculates both roots of the quadratic equation. The reference selects
  // the nearest root ahead of the packet where the radial speed of the packet agrees with the boundary type: greater
  // than the shell speed for a packet that leaves an outer shell, less for a packet that an inner shell overtakes.
  rngstate_type rngstate{747};
  bool roots_agree = true;
  for (int i = 0; i < 10000; i++) {
    const auto random_radial_dir = get_rand_isotropic_unitvec(rngstate);
    const auto pos = vec_scale(random_radial_dir, 2. * rng_uniform(rngstate));
    const auto dir = get_rand_isotropic_unitvec(rngstate);
    const double packet_speed = 0.3 + (1.7 * rng_uniform(rngstate));
    const double shell_radius_at_tstart = 0.5 + rng_uniform(rngstate);
    const double tstart = 0.5 + rng_uniform(rngstate);
    const double shell_speed = shell_radius_at_tstart / tstart;
    // the coefficients of a * d^2 + b * d + c = 0 for |pos + d * dir| = R(d)
    const double a = 1. - pow2(shell_speed / packet_speed);
    const double b = 2 * (dot(dir, pos) - (shell_radius_at_tstart * shell_speed / packet_speed));
    const double c = dot(pos, pos) - pow2(shell_radius_at_tstart);
    const double discriminant = pow2(b) - (4 * a * c);
    if (discriminant <= 0.) {
      continue;
    }
    const bool packet_inside_shell = c < 0.;
    double expected_distance = -1.;
    for (const double root : {(-b + std::sqrt(discriminant)) / (2 * a), (-b - std::sqrt(discriminant)) / (2 * a)}) {
      const auto pos_at_root = get_pos_on_path(pos, dir, root);
      const double radial_speed_at_root = dot(dir, pos_at_root) * packet_speed / vec_len(pos_at_root);
      const bool packet_overtakes_shell = radial_speed_at_root > shell_speed;
      if (root >= 0. && packet_overtakes_shell == packet_inside_shell &&
          (expected_distance < 0. || root < expected_distance)) {
        expected_distance = root;
      }
    }
    const double distance_to_crossing = packet_inside_shell
                                            ? grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(
                                                  pos, dir, packet_speed, shell_radius_at_tstart, tstart)
                                            : grid::expanding_shell_intersection<grid::BoundaryType::LOWER>(
                                                  pos, dir, packet_speed, shell_radius_at_tstart, tstart);
    roots_agree = roots_agree && crossing_distance_agrees(distance_to_crossing, expected_distance, 1e-6);
  }
  check(roots_agree, "the selected root agrees with the reference for random paths");
}

auto polar_angle_from_positive_z(const Vec3d& pos) -> double { return std::atan2(std::hypot(pos[0], pos[1]), pos[2]); }

void test_spherical_angle_boundary_intersections() {
  std::println("cos(theta) cone and phi half-plane intersections...");
  using grid::BoundaryType;
  const double cos45 = std::numbers::sqrt2 / 2.;

  // A path parallel to the z axis at the distance 1 from it has theta = 45 degrees at z = 1. cos(theta) = z / r
  // increases on an upward path and decreases on a downward path.
  check_close(grid::costheta_cone_intersection<BoundaryType::UPPER>(Vec3d{1., 0., 0.}, Vec3d{0., 0., 1.}, cos45), 1.,
              1e-12, "cos(theta) increases through cos(45 degrees) on an upward path beside the z axis");
  check(grid::costheta_cone_intersection<BoundaryType::LOWER>(Vec3d{1., 0., 0.}, Vec3d{0., 0., 1.}, cos45) < 0.,
        "cos(theta) does not decrease through cos(45 degrees) on an upward path beside the z axis");
  check_close(grid::costheta_cone_intersection<BoundaryType::LOWER>(Vec3d{1., 0., 0.}, Vec3d{0., 0., -1.}, -cos45), 1.,
              1e-12, "cos(theta) decreases through cos(135 degrees) on a downward path beside the z axis");
  // The cone with cos(theta) = 0 is the plane z = 0.
  check_close(grid::costheta_cone_intersection<BoundaryType::LOWER>(Vec3d{1., 0., 0.5}, Vec3d{0., 0., -1.}, 0.), 0.5,
              1e-12, "cos(theta) decreases through 0 where a downward path meets the plane z = 0");
  check(grid::costheta_cone_intersection<BoundaryType::UPPER>(Vec3d{1., 0., 0.5}, Vec3d{0., 0., -1.}, 0.) < 0.,
        "cos(theta) does not increase through 0 on a downward path");
  // cos(theta) is constant on a radial path, e.g. the path of a new packet.
  const auto radial_dir = vec_norm(Vec3d{1., 1., 1.});
  check(grid::costheta_cone_intersection<BoundaryType::UPPER>(Vec3d{1., 1., 1.}, radial_dir, cos45) < 0. &&
            grid::costheta_cone_intersection<BoundaryType::LOWER>(Vec3d{1., 1., 1.}, radial_dir, cos45) < 0.,
        "a radial path crosses no cone");
  // A direction along the cone gives a path that comes near to the cone and does not cross it.
  check(grid::costheta_cone_intersection<BoundaryType::UPPER>(Vec3d{1., 0., 0.}, Vec3d{cos45, 0., cos45}, cos45) < 0.,
        "a path parallel to the cone does not cross it");

  // phi increases from 315 degrees through 0 on a path along +y at x = 1.
  check_close(grid::phi_halfplane_intersection<BoundaryType::UPPER>(Vec3d{1., -1., 0.3}, Vec3d{0., 1., 0.}, 1., 0.), 1.,
              1e-12, "phi increases through 0 where a path along +y meets the plane y = 0 at x > 0");
  check(grid::phi_halfplane_intersection<BoundaryType::LOWER>(Vec3d{1., -1., 0.3}, Vec3d{0., 1., 0.}, 1., 0.) < 0.,
        "phi does not decrease on a path with a positive z component of pos x dir");
  // The same path at x = -1 meets the plane y = 0 at phi = 180 degrees, which is the other half of the plane.
  check(grid::phi_halfplane_intersection<BoundaryType::UPPER>(Vec3d{-1., -1., 0.3}, Vec3d{0., 1., 0.}, 1., 0.) < 0. &&
            grid::phi_halfplane_intersection<BoundaryType::LOWER>(Vec3d{-1., -1., 0.3}, Vec3d{0., 1., 0.}, 1., 0.) < 0.,
        "a path that meets the other half of the plane does not cross phi = 0");

  // Known crossings of cones near the plane z = 0, where the random paths below have no reliable reference. A path
  // along -z at x = 0.5 meets the cone at z = 0.5 / tan(theta_edge), and cos(theta) decreases there. A path along +z
  // meets the same point, and cos(theta) increases there.
  for (const double theta_offset : {1e-6, -1e-6, 1e-4, -1e-4}) {
    const double theta_edge = (PI / 2) + theta_offset;
    const double z_at_cone = 0.5 / std::tan(theta_edge);
    check_close(grid::costheta_cone_intersection<BoundaryType::LOWER>(Vec3d{0.5, 0., 1.}, Vec3d{0., 0., -1.},
                                                                      std::cos(theta_edge)),
                1. - z_at_cone, 1e-9, "a path along -z crosses a cone near the plane z = 0 where cos(theta) decreases");
    check_close(grid::costheta_cone_intersection<BoundaryType::UPPER>(Vec3d{0.5, 0., -1.}, Vec3d{0., 0., 1.},
                                                                      std::cos(theta_edge)),
                1. + z_at_cone, 1e-9, "a path along +z crosses a cone near the plane z = 0 where cos(theta) increases");
  }

  // Compare random paths with a reference that finds each point of the path on the full surface (both cones of a
  // double cone, or the full plane). The reference keeps a point if it is on the boundary itself and if the angle
  // changes there in the sense of the boundary type. It finds that sense from the angle before and after the point.
  rngstate_type rngstate{8571};
  bool cone_roots_agree = true;
  bool halfplane_roots_agree = true;
  const double step_for_sense = 1e-6;
  for (int i = 0; i < 20000; i++) {
    const auto random_radial_dir = get_rand_isotropic_unitvec(rngstate);
    const auto pos = vec_scale(random_radial_dir, 0.1 + (2. * rng_uniform(rngstate)));
    const auto dir = get_rand_isotropic_unitvec(rngstate);

    // some cones are very near to the polar axis or to the plane z = 0, where a simple formula loses precision
    double theta_edge = 0.05 + ((PI - 0.1) * rng_uniform(rngstate));
    if (i % 10 == 0) {
      theta_edge = (PI / 2) + ((i % 20 == 0) ? 1e-6 : -1e-6);
    } else if (i % 10 == 1) {
      theta_edge = (i % 20 == 1) ? 1e-3 : PI - 1e-3;
    }
    const double cos_edge = std::cos(theta_edge);
    const double a = pow2(dir[2]) - pow2(cos_edge);
    const double half_b = (pos[2] * dir[2]) - (pow2(cos_edge) * dot(pos, dir));
    const double c = pow2(pos[2]) - (pow2(cos_edge) * dot(pos, pos));
    const double quarter_discriminant = pow2(half_b) - (a * c);
    for (const bool theta_increases : {true, false}) {
      double expected_distance = -1.;
      if (quarter_discriminant > 0.) {
        for (const double root :
             {(-half_b + std::sqrt(quarter_discriminant)) / a, (-half_b - std::sqrt(quarter_discriminant)) / a}) {
          const double theta_before = polar_angle_from_positive_z(get_pos_on_path(pos, dir, root - step_for_sense));
          const double theta_after = polar_angle_from_positive_z(get_pos_on_path(pos, dir, root + step_for_sense));
          const bool is_on_this_cone = (get_pos_on_path(pos, dir, root)[2] * cos_edge) > 0.;
          if (root >= 0. && is_on_this_cone && ((theta_after > theta_before) == theta_increases) &&
              (expected_distance < 0. || root < expected_distance)) {
            expected_distance = root;
          }
        }
      }
      // cos(theta) decreases where theta increases, thus that crossing is a LOWER boundary of cos(theta)
      const double distance_to_crossing =
          theta_increases ? grid::costheta_cone_intersection<BoundaryType::LOWER>(pos, dir, cos_edge)
                          : grid::costheta_cone_intersection<BoundaryType::UPPER>(pos, dir, cos_edge);
      // the reference loses precision for a cone near the plane z = 0, and it has no result within one step of zero
      const bool reference_is_reliable = std::abs(cos_edge) > 1e-3 && std::abs(expected_distance) > 1e-4;
      if (reference_is_reliable) {
        cone_roots_agree = cone_roots_agree && crossing_distance_agrees(distance_to_crossing, expected_distance, 1e-6);
      } else if (!std::isfinite(distance_to_crossing)) {
        cone_roots_agree = false;
      } else if (distance_to_crossing >= 0.) {
        // the result must be a point of the cone, where theta changes in the sense of the boundary type
        const double theta_before =
            polar_angle_from_positive_z(get_pos_on_path(pos, dir, distance_to_crossing - step_for_sense));
        const double theta_after =
            polar_angle_from_positive_z(get_pos_on_path(pos, dir, distance_to_crossing + step_for_sense));
        const double theta_at_crossing = polar_angle_from_positive_z(get_pos_on_path(pos, dir, distance_to_crossing));
        cone_roots_agree = cone_roots_agree && std::abs(theta_at_crossing - theta_edge) < 1e-9 &&
                           ((theta_after > theta_before) == theta_increases);
      }
    }

    const double phi_edge = 2 * PI * rng_uniform(rngstate);
    const double distance_from_plane = (std::cos(phi_edge) * pos[1]) - (std::sin(phi_edge) * pos[0]);
    const double distance_from_plane_rate = (std::cos(phi_edge) * dir[1]) - (std::sin(phi_edge) * dir[0]);
    const double distance_to_plane = -distance_from_plane / distance_from_plane_rate;
    const auto pos_at_plane = get_pos_on_path(pos, dir, distance_to_plane);
    const bool is_on_this_half = ((std::cos(phi_edge) * pos_at_plane[0]) + (std::sin(phi_edge) * pos_at_plane[1])) > 0.;
    const bool phi_increases_on_path = ((pos[0] * dir[1]) - (pos[1] * dir[0])) > 0.;
    for (const bool phi_increases : {true, false}) {
      const double expected_distance =
          (distance_to_plane >= 0. && is_on_this_half && (phi_increases_on_path == phi_increases)) ? distance_to_plane
                                                                                                   : -1.;
      const double distance_to_crossing =
          phi_increases
              ? grid::phi_halfplane_intersection<BoundaryType::UPPER>(pos, dir, std::cos(phi_edge), std::sin(phi_edge))
              : grid::phi_halfplane_intersection<BoundaryType::LOWER>(pos, dir, std::cos(phi_edge), std::sin(phi_edge));
      halfplane_roots_agree =
          halfplane_roots_agree && crossing_distance_agrees(distance_to_crossing, expected_distance, 1e-9);
    }
  }
  check(cone_roots_agree, "the selected crossing of a cos(theta) cone agrees with the reference for random paths");
  check(halfplane_roots_agree, "the selected crossing of a phi half-plane agrees with the reference for random paths");
}

// Follow a straight packet path through a spherical propagation grid to the escape. Return false if a step breaks a
// rule: each step must stay in the cell that holds its middle point, and the sum of the steps must be the distance
// to the outer surface of the grid.
// With use_two_half_steps, the packet goes to the middle point first. This gives a different rounding of the position.
auto path_through_spherical_grid_is_consistent(const Vec3d& pos_start, const Vec3d& dir, const double time_start,
                                               const int cellindex_start, const bool use_two_half_steps = false)
    -> bool {
  const double distance_to_surface = grid::expanding_shell_intersection<grid::BoundaryType::UPPER>(
      pos_start, dir, CLIGHT_PROP, globals::rmax * time_start / globals::tmin, time_start);
  auto pos = pos_start;
  double time = time_start;
  int cellindex = cellindex_start;
  double distance_sum = 0.;
  const int max_steps = 4 * static_cast<int>(grid::ngrid);
  for (int step = 0; step < max_steps; step++) {
    const auto [distance, next_cellindex] = grid::boundary_distance(dir, pos, time, cellindex);
    if (!(distance >= 0.)) {
      return false;
    }
    const double half_distance = distance / 2.;
    const double time_at_middle = time + (half_distance / CLIGHT_PROP);
    const auto pos_at_middle = get_pos_on_path(pos, dir, half_distance);
    // A step near the rounding error of the start position has no definite cell
    const double position_rounding = std::numeric_limits<double>::epsilon() * vec_len(pos_start) * time / time_start;
    if (distance > 16. * position_rounding &&
        grid::get_cellindex_from_pos(pos_at_middle, time_at_middle) != cellindex) {
      return false;
    }
    if (use_two_half_steps) {
      pos = get_pos_on_path(pos_at_middle, dir, half_distance);
      time = time_at_middle + (half_distance / CLIGHT_PROP);
    } else {
      pos = get_pos_on_path(pos, dir, distance);
      time += distance / CLIGHT_PROP;
    }
    distance_sum += distance;
    if (next_cellindex < 0) {
      return std::abs(distance_sum - distance_to_surface) <= 1e-9 * distance_to_surface;
    }
    cellindex = next_cellindex;
  }
  return false;
}

void test_spherical_grid_boundary_distance() {
  std::println("packet paths through spherical grids...");
  globals::tmin = 1e5;
  globals::max_path_step = 1e35;
  const double vmax = 0.3 * CLIGHT;

  const auto get_uniform_edges = [](const double last_edge, const int num_cells) {
    std::vector<double> edges(num_cells + 1);
    for (int i = 0; i <= num_cells; i++) {
      edges[i] = last_edge * i / num_cells;
    }
    edges.back() = last_edge;
    return edges;
  };
  const std::vector<double> vel_r_edges_not_uniform{0., 0.02 * vmax, 0.1 * vmax, 0.15 * vmax, 0.5 * vmax, vmax};
  // the polar edges are values of cos(theta) from -1 to 1. These are uniform, with an edge at the plane z = 0
  const std::vector<double> costheta_edges_with_equator{-1., -0.5, 0., 0.5, 1.};
  const std::vector<double> costheta_edges_without_equator{-1., std::cos(2.0), std::cos(1.2), std::cos(0.3), 1.};
  const std::vector<double> costheta_edges_uniform_in_theta{
      -1., std::cos(0.8 * PI), std::cos(0.6 * PI), std::cos(0.4 * PI), std::cos(0.2 * PI), 1.,
  };
  // the second azimuthal cell is wider than pi
  const std::vector<double> phi_edges_with_wide_cell{0., 1.0, 4.5, 2 * PI};

  struct SphericalGridCase {
    GridType gridtype{GridType::SPHERICAL3D};
    std::vector<double> vel_r_edges;
    std::vector<double> costheta_edges;
    std::vector<double> phi_edges;
  };
  const std::vector<SphericalGridCase> gridcases{
      {
          .vel_r_edges = get_uniform_edges(vmax, 6),
          .costheta_edges = costheta_edges_uniform_in_theta,
          .phi_edges = get_uniform_edges(2 * PI, 16),
      },
      {
          .vel_r_edges = vel_r_edges_not_uniform,
          .costheta_edges = costheta_edges_with_equator,
          .phi_edges = get_uniform_edges(2 * PI, 2),
      },
      {
          .vel_r_edges = vel_r_edges_not_uniform,
          .costheta_edges = costheta_edges_without_equator,
          .phi_edges = phi_edges_with_wide_cell,
      },
      {
          .vel_r_edges = get_uniform_edges(vmax, 1),
          .costheta_edges = {-1., 1.},
          .phi_edges = get_uniform_edges(2 * PI, 1),
      },
      {
          .gridtype = GridType::SPHERICAL2D,
          .vel_r_edges = vel_r_edges_not_uniform,
          .costheta_edges = costheta_edges_with_equator,
          .phi_edges = {},
      },
      {
          .gridtype = GridType::SPHERICAL2D,
          .vel_r_edges = get_uniform_edges(vmax, 8),
          .costheta_edges = costheta_edges_without_equator,
          .phi_edges = {},
      },
  };

  rngstate_type rngstate{3141};
  for (const auto& gridcase : gridcases) {
    grid::setup_spherical_grid_from_edges(gridcase.gridtype, gridcase.vel_r_edges, gridcase.costheta_edges,
                                          gridcase.phi_edges);
    const auto num_cells = static_cast<int>(grid::ngrid);

    double volume_sum = 0.;
    for (int cellindex = 0; cellindex < num_cells; cellindex++) {
      volume_sum += grid::get_propcell_volume_tmin(cellindex);
    }
    check_close(volume_sum, 4. / 3. * PI * pow3(globals::rmax), 1e-12,
                "the cells of a spherical grid fill the sphere of the outer radius");

    bool random_positions_are_in_their_cells = true;
    bool random_paths_are_consistent = true;
    for (int i = 0; i < 3000; i++) {
      const int cellindex = std::min(static_cast<int>(rng_uniform(rngstate) * num_cells), num_cells - 1);
      const auto pos_tmin = grid::get_propcell_random_xyz_position_tmin(cellindex, rngstate);
      random_positions_are_in_their_cells =
          random_positions_are_in_their_cells && (grid::get_cellindex_from_pos(pos_tmin, globals::tmin) == cellindex);
      // the cells keep their velocity coordinates, thus the position at a later time is in the same cell
      const double time_start = globals::tmin * (1. + (3. * rng_uniform(rngstate)));
      const auto pos_start = vec_scale(pos_tmin, time_start / globals::tmin);
      random_paths_are_consistent =
          random_paths_are_consistent && path_through_spherical_grid_is_consistent(
                                             pos_start, get_rand_isotropic_unitvec(rngstate), time_start, cellindex);
    }
    check(random_positions_are_in_their_cells, "a random position of a cell of a spherical grid is in that cell");
    check(random_paths_are_consistent, "random paths through a spherical grid change cell at the cell boundaries");

    // Paths through the points where many cells meet: the centre, and the z axis. Paths with a constant angle: along
    // the z axis direction, radial, and in the plane z = 0. Each start position is in its cell at tmin.
    bool special_paths_are_consistent = true;
    for (int i = 0; i < 300; i++) {
      const int cellindex = std::min(static_cast<int>(rng_uniform(rngstate) * num_cells), num_cells - 1);
      const auto pos = grid::get_propcell_random_xyz_position_tmin(cellindex, rngstate);
      const auto dir_to_centre = vec_scale(vec_norm(pos), -1.);
      const double rcyl = std::hypot(pos[0], pos[1]);
      // towards the point of the z axis at a random height
      const auto dir_to_axis =
          vec_norm(Vec3d{-pos[0], -pos[1], (rng_uniform(rngstate) - 0.5) * 2. * (rcyl + std::abs(pos[2]))});
      for (const auto& dir : {dir_to_centre, vec_norm(pos), Vec3d{0., 0., 1.}, Vec3d{0., 0., -1.}, dir_to_axis}) {
        special_paths_are_consistent = special_paths_are_consistent &&
                                       path_through_spherical_grid_is_consistent(pos, dir, globals::tmin, cellindex);
      }
      // a path in the plane z = 0, which is a cell boundary of some of the grids
      const auto pos_in_plane = Vec3d{pos[0], pos[1], 0.};
      const auto dir_in_plane = vec_norm(Vec3d{rng_uniform(rngstate) - 0.5, rng_uniform(rngstate) - 0.5, 0.});
      special_paths_are_consistent =
          special_paths_are_consistent &&
          path_through_spherical_grid_is_consistent(pos_in_plane, dir_in_plane, globals::tmin,
                                                    grid::get_cellindex_from_pos(pos_in_plane, globals::tmin));
    }
    check(special_paths_are_consistent,
          "paths through the centre, through the z axis, along the z direction, and in the plane z = 0 change cell "
          "at the cell boundaries");

    if (num_cells == 1) {
      const double initial_radius = 0.5 * globals::rmax;
      const auto [distance, next_cellindex] =
          grid::boundary_distance(Vec3d{1., 0., 0.}, Vec3d{initial_radius, 0., 0.}, globals::tmin, 0);
      check(next_cellindex < 0, "a radial packet leaves the single cell in one step");
      check_close(distance, (globals::rmax - initial_radius) / (1. - (vmax / CLIGHT_PROP)), 1e-12,
                  "a radial packet reaches the outer shell at the analytic distance");
      continue;
    }

    // At normal incidence, a packet 3 cm inside an angular boundary has 3 cm to travel before it changes cell.
    bool angular_distances_agree = true;
    constexpr double distance_from_boundary = 3.;
    const double radius = 0.3 * globals::rmax;
    const auto path_crosses_at_boundary = [radius](const Vec3d& pos_on_boundary, const Vec3d& normal,
                                                   const double sense) {
      const auto pos = get_pos_on_path(pos_on_boundary, normal, -sense * distance_from_boundary);
      const auto pos_after_boundary = get_pos_on_path(pos_on_boundary, normal, sense * distance_from_boundary);
      const auto dir = vec_scale(normal, sense);
      const int cellindex = grid::get_cellindex_from_pos(pos, globals::tmin);
      const int cellindex_after = grid::get_cellindex_from_pos(pos_after_boundary, globals::tmin);
      const auto [distance, next_cellindex] = grid::boundary_distance(dir, pos, globals::tmin, cellindex);
      return cellindex != cellindex_after && next_cellindex == cellindex_after && distance > 0. &&
             std::abs(distance - distance_from_boundary) < 12. * std::numeric_limits<double>::epsilon() * radius;
    };
    for (const double sense : {1., -1.}) {
      for (auto edgeindex = 1Z; edgeindex < std::ssize(gridcase.costheta_edges) - 1; edgeindex++) {
        const double theta = std::acos(gridcase.costheta_edges[edgeindex]);
        const double phi = 0.3;
        const auto pos_on_cone =
            vec_scale(Vec3d{std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)}, radius);
        const Vec3d dir_of_theta{std::cos(theta) * std::cos(phi), std::cos(theta) * std::sin(phi), -std::sin(theta)};
        angular_distances_agree = angular_distances_agree && path_crosses_at_boundary(pos_on_cone, dir_of_theta, sense);
      }
      for (auto edgeindex = 0Z; edgeindex < std::ssize(gridcase.phi_edges) - 1 && gridcase.phi_edges.size() > 2;
           edgeindex++) {
        const double theta = 1.;
        const double phi = gridcase.phi_edges[edgeindex];
        const auto pos_on_halfplane =
            vec_scale(Vec3d{std::sin(theta) * std::cos(phi), std::sin(theta) * std::sin(phi), std::cos(theta)}, radius);
        const Vec3d dir_of_phi{-std::sin(phi), std::cos(phi), 0.};
        angular_distances_agree =
            angular_distances_agree && path_crosses_at_boundary(pos_on_halfplane, dir_of_phi, sense);
      }
    }
    check(angular_distances_agree,
          "a packet inside an angular boundary travels to that boundary before it changes cell");
  }
}

void test_spherical_grid_grazing_paths() {
  globals::tmin = 1.e5;
  globals::max_path_step = 1.e35;
  const std::array vel_r_edges{0., 1.e10};
  const std::array costheta_edges{-1., 0., 1.};

  const auto stays_in_cell_until_escape = [](Vec3d pos, const Vec3d& dir) {
    double time = globals::tmin;
    const int cellindex = grid::get_cellindex_from_pos(pos, time);
    for (int step = 0; step < 100; ++step) {
      const auto [distance, next_cellindex] = grid::boundary_distance(dir, pos, time, cellindex);
      if (!(distance > 0.)) {
        return false;
      }
      if (next_cellindex < 0) {
        return true;
      }
      if (next_cellindex != cellindex) {
        return false;
      }
      pos = get_pos_on_path(pos, dir, distance);
      time += distance / CLIGHT_PROP;
    }
    return false;
  };
  grid::setup_spherical_grid_from_edges(GridType::SPHERICAL2D, vel_r_edges, costheta_edges, {});
  check(stays_in_cell_until_escape({-1.e12, 0., -5.}, {1., 0., 0.}),
        "a ray 5 cm below the equator stays in the lower hemisphere");
  const Vec3d pos_near_radial{-3.e12, 0., -4.e12};
  check(path_through_spherical_grid_is_consistent(pos_near_radial, {0.6, 0., 0.8}, globals::tmin,
                                                  grid::get_cellindex_from_pos(pos_near_radial, globals::tmin)),
        "a nearly radial packet crosses the equator and escapes in a finite number of steps");
  const Vec3d pos_below_equator{1.e12, 0., -3.};
  constexpr double distance_to_plane = 1.e13;
  constexpr double normal_component = 3. / distance_to_plane;
  const int southern_cell = grid::get_cellindex_from_pos(pos_below_equator, globals::tmin);
  const auto [equator_distance, northern_cell] =
      grid::boundary_distance({1., 0., normal_component}, pos_below_equator, globals::tmin, southern_cell);
  check_close(equator_distance, distance_to_plane, 2.e-15, "a ray crosses the equator at the distance -z / dir_z");
  check(northern_cell == 1, "a ray that crosses the equator from below enters the northern cell");
  const Vec3d pos_at_origin{0., 0., 0.};
  const Vec3d direction_from_origin{0., 0., 1.};
  const auto [distance_at_origin, outgoing_cell] = grid::boundary_distance(
      direction_from_origin, pos_at_origin, globals::tmin, grid::get_cellindex_from_pos(pos_at_origin, globals::tmin));
  const auto [distance_after_origin, cell_after_origin] =
      grid::boundary_distance(direction_from_origin, pos_at_origin, globals::tmin, outgoing_cell);
  check(distance_at_origin == 0. && outgoing_cell == 1 && distance_after_origin > 0. && cell_after_origin < 0,
        "a packet at the origin enters the outgoing cell and travels a positive distance to the outer boundary");
  const std::array costheta_edges_with_cone{-1., std::sqrt(0.5), 1.};
  grid::setup_spherical_grid_from_edges(GridType::SPHERICAL2D, vel_r_edges, costheta_edges_with_cone, {});
  check(stays_in_cell_until_escape({-5., 105., 100.}, {1., 0., 0.}),
        "a ray with cylindrical radius above z along its whole path misses the cone at 45 degrees");

  const std::array costheta_edges_at_tangent{-1., 0.8, 1.};
  grid::setup_spherical_grid_from_edges(GridType::SPHERICAL2D, vel_r_edges, costheta_edges_at_tangent, {});
  // For positive distance d, z/r = 4/sqrt(25 + d^2) is below the cone edge.
  const auto [tangent_distance, cell_after_tangent] =
      grid::boundary_distance({0., 1., 0.}, {3., 0., 4.}, globals::tmin, 1);
  check(tangent_distance == 0. && cell_after_tangent == 0,
        "a ray at its greatest polar cosine enters the cell on the equator side of the boundary");

  const std::array phi_edges{0., PI, 2 * PI};
  const std::array full_polar_cell{-1., 1.};
  grid::setup_spherical_grid_from_edges(GridType::SPHERICAL3D, vel_r_edges, full_polar_cell, phi_edges);
  check(stays_in_cell_until_escape({-1.e12, -5., 1.e11}, {1., 0., 0.}),
        "a ray that passes 5 cm from the z axis stays on the negative y side");
  const Vec3d pos_below_azimuthal_boundary{1.e12, -3., 1.e11};
  const int cell_before_boundary = grid::get_cellindex_from_pos(pos_below_azimuthal_boundary, globals::tmin);
  const auto [azimuthal_distance, cell_after_boundary] = grid::boundary_distance(
      {1., normal_component, 0.}, pos_below_azimuthal_boundary, globals::tmin, cell_before_boundary);
  check_close(azimuthal_distance, distance_to_plane, 2.e-15,
              "a ray crosses the azimuthal boundary at the distance -y / dir_y");
  check(cell_after_boundary == 0, "a ray that crosses the positive x half-plane enters the first azimuthal cell");
}

void test_spherical_grid_paths_near_centre_and_axis() {
  constexpr std::array vel_r_edges{0., 2.e9, 4.e9, 6.e9, 8.e9, 1.e10};
  constexpr std::array costheta_edges{-1., -0.65, -0.2, 0.15, 0.7, 1.};
  constexpr std::array phi_edges{
      0., PI / 4., PI / 2., 3. * PI / 4., PI, 5. * PI / 4., 3. * PI / 2., 7. * PI / 4., 2. * PI,
  };
  globals::tmin = 1.e5;
  globals::max_path_step = 1.e35;
  rngstate_type rngstate{2718};
  bool paths_are_consistent = true;
  for (const auto gridtype : {GridType::SPHERICAL3D, GridType::SPHERICAL2D}) {
    const auto grid_phi_edges =
        (gridtype == GridType::SPHERICAL3D) ? std::span<const double>{phi_edges} : std::span<const double>{};
    grid::setup_spherical_grid_from_edges(gridtype, vel_r_edges, costheta_edges, grid_phi_edges);
    for (const bool use_two_half_steps : {false, true}) {
      for (const bool passes_near_z_axis : {false, true}) {
        for (int i = 0; i < 2000; ++i) {
          const auto dir = get_rand_isotropic_unitvec(rngstate);
          const double start_distance = globals::rmax * (0.2 + (0.3 * rng_uniform(rngstate)));
          // The impact parameter is zero, or log-uniform between 1e-18 and 1e-1 of the start distance.
          const double log10_impact_fraction = -1. - (18. * rng_uniform(rngstate));
          const double impact_parameter =
              (log10_impact_fraction < -18.) ? 0. : start_distance * std::pow(10., log10_impact_fraction);
          const Vec3d point_on_centre_or_axis =
              passes_near_z_axis ? Vec3d{0., 0., start_distance * (rng_uniform(rngstate) - 0.5)} : Vec3d{0., 0., 0.};
          const Vec3d axis_of_offset = passes_near_z_axis ? Vec3d{0., 0., 1.} : get_rand_isotropic_unitvec(rngstate);
          const auto offset_dir = vec_norm(cross_prod(dir, axis_of_offset));
          Vec3d pos{};
          for (int axis = 0; axis < 3; axis++) {
            pos[axis] =
                point_on_centre_or_axis[axis] + (impact_parameter * offset_dir[axis]) - (start_distance * dir[axis]);
          }
          paths_are_consistent =
              paths_are_consistent &&
              path_through_spherical_grid_is_consistent(
                  pos, dir, globals::tmin, grid::get_cellindex_from_pos(pos, globals::tmin), use_two_half_steps);
        }
      }
    }
  }
  check(paths_are_consistent,
        "paths that pass near the centre or near the z axis of a 2D or a 3D spherical grid stay in each cell until "
        "they reach its boundary");
}

// The polar index of a spherical grid counts from the -z axis. A test of paths alone does not find a grid with the
// opposite sense, because such a grid agrees with itself.
void test_spherical_grid_polar_sense() {
  std::println("polar cells of a spherical grid from -z to +z...");
  globals::tmin = 1e5;
  globals::max_path_step = 1e35;
  const std::vector<double> vel_r_edges{0., 0.3 * CLIGHT};
  const std::vector<double> costheta_edges{-1., 0.2, 1.};
  grid::setup_spherical_grid_from_edges(GridType::SPHERICAL2D, vel_r_edges, costheta_edges, {});
  const double rmax = globals::rmax;

  check(grid::get_cellindex_from_pos(Vec3d{0.1 * rmax, 0., -0.5 * rmax}, globals::tmin) == 0 &&
            grid::get_cellindex_from_pos(Vec3d{0., 0., -0.5 * rmax}, globals::tmin) == 0,
        "a position at -z is in the first polar cell");
  check(grid::get_cellindex_from_pos(Vec3d{0.1 * rmax, 0., 0.5 * rmax}, globals::tmin) == 1 &&
            grid::get_cellindex_from_pos(Vec3d{0., 0., 0.5 * rmax}, globals::tmin) == 1,
        "a position at +z is in the last polar cell");
  // the plane z = 0 has cos(theta) = 0, which is below the edge at 0.2
  check(grid::get_cellindex_from_pos(Vec3d{0.5 * rmax, 0., 0.}, globals::tmin) == 0,
        "a position in the plane z = 0 is in the polar cell that holds cos(theta) = 0");
  // the first cell holds cos(theta) from -1 to 0.2, which is the fraction 0.6 of the sphere
  check_close(grid::get_propcell_volume_tmin(0), 0.6 * 4. / 3. * PI * pow3(rmax), 1e-12,
              "the volume of the first polar cell is the part of the sphere with cos(theta) below the edge");

  // An upward path at the distance 0.1 rmax from the z axis meets the cone at z = 0.1 rmax * cos / sin of the edge.
  const double z_at_cone = 0.1 * rmax * 0.2 / std::sqrt(1. - pow2(0.2));
  const auto [distance, next_cellindex] =
      grid::boundary_distance(Vec3d{0., 0., 1.}, Vec3d{0.1 * rmax, 0., -0.5 * rmax}, globals::tmin, 0);
  check_close(distance, (0.5 * rmax) + z_at_cone, 1e-12, "an upward path from the first polar cell meets its cone");
  check(next_cellindex == 1, "an upward path goes from the first polar cell into the last polar cell");
}

void test_cylindrical_grid_path_along_z_axis() {
  std::println("paths along the z axis through a cylindrical grid...");
  globals::tmin = 2e4;
  globals::max_path_step = 1e35;
  constexpr int num_rcyl_cells = 9;
  grid::setup_cylindrical_grid(num_rcyl_cells, 4, 0.2 * CLIGHT);
  const double rcyl_inner_tmin = globals::rmax / num_rcyl_cells;
  const int cellindex =
      grid::get_cellindex_from_pos(Vec3d{1.5 * rcyl_inner_tmin, 0., 0.25 * globals::rmax}, globals::tmin);
  const int inner_cellindex =
      grid::get_cellindex_from_pos(Vec3d{0.5 * rcyl_inner_tmin, 0., 0.25 * globals::rmax}, globals::tmin);

  // The packet is 1 ulp outside the inner cylinder of its cell. The cylinder expands, and the packet keeps its radius.
  bool inner_cylinder_overtakes_packet = true;
  for (int i = 0; i < 2000; i++) {
    const double tstart = globals::tmin * (1. + (0.01 * i));
    const double rcyl = std::nextafter(rcyl_inner_tmin / globals::tmin * tstart, INFINITY);
    for (const double dir_z : {1., -1.}) {
      const auto [distance, next_cellindex] = grid::boundary_distance(
          Vec3d{0., 0., dir_z}, Vec3d{rcyl, 0., 0.25 * globals::vmax * tstart}, tstart, cellindex);
      inner_cylinder_overtakes_packet =
          inner_cylinder_overtakes_packet && next_cellindex == inner_cellindex && distance < 1e-12 * rcyl;
    }
  }
  check(inner_cylinder_overtakes_packet,
        "a path along the z axis just outside the inner cylinder goes into the inner cell after a short distance");
}

void test_escapedirectionbin() {
  std::println("get_escapedirectionbin...");
  rngstate_type rngstate{5501};
  constexpr int ndirs = 200000;
  std::array<int, MABINS> bincounts{};
  bool all_in_range = true;
  for (int n = 0; n < ndirs; n++) {
    const auto dirbin = get_escapedirectionbin(get_rand_isotropic_unitvec(rngstate));
    if (dirbin >= 0 && dirbin < MABINS) {
      bincounts[dirbin]++;
    } else {
      all_in_range = false;
    }
  }
  check(all_in_range, "escape direction bins are all within [0, MABINS)");

  // every bin covers an equal solid angle, so isotropic directions should fill them equally
  check_counts_of_equally_likely_outcomes(
      bincounts, ndirs, "isotropic directions fill all direction bins of equal solid angle to within 6 sigma");

  // Pin the azimuthal ordering that artistools depends on (see the comment in get_escapedirectionbin):
  // the bins NPHIBINS/2..(NPHIBINS - 1) cover phi = 0..pi in increasing order, and the bins
  // 0..(NPHIBINS/2 - 1) cover phi = 2 pi..pi in decreasing order. The directions lie in the
  // costheta = 0 plane, which falls in costhetabin NCOSTHETABINS / 2.
  bool phibin_mapping_ok = true;
  for (int k = 0; k < NPHIBINS; k++) {
    const double phi = (k + 0.5) * 2. * PI / NPHIBINS;
    const auto dir = Vec3d{std::cos(phi), std::sin(phi), 0.};
    const int expectedphibin = (phi < PI) ? (NPHIBINS / 2) + k : NPHIBINS - 1 - k;
    const int expectedbin = ((NCOSTHETABINS / 2) * NPHIBINS) + expectedphibin;
    phibin_mapping_ok = phibin_mapping_ok && (get_escapedirectionbin(dir) == expectedbin);
  }
  check(phibin_mapping_ok, "escape direction phi bins keep the documented phi-to-bin mapping");
}

void test_frame_transform() {
  std::println("frame_transform...");
  rngstate_type rngstate{99001};
  bool roundtrip_ok = true;
  for (int trial = 0; trial < 100; trial++) {
    const auto n_rf = get_rand_isotropic_unitvec(rngstate);
    const double pol_p = rng_uniform(rngstate) * 0.9;
    const double pol_angle = rng_uniform(rngstate) * 2. * PI;
    const double q0 = pol_p * std::cos(pol_angle);
    const double u0 = pol_p * std::sin(pol_angle);
    const auto vel_dir = get_rand_isotropic_unitvec(rngstate);
    const auto vel = vec_scale(vel_dir, rng_uniform(rngstate) * 0.2 * CLIGHT);

    const auto [n_cmf, q_cmf, u_cmf] = frame_transform(n_rf, q0, u0, vel);
    const auto [n_rf2, q2, u2] = frame_transform(n_cmf, q_cmf, u_cmf, vec_scale(vel, -1.));
    for (int d = 0; d < 3; d++) {
      roundtrip_ok = roundtrip_ok && (std::abs(n_rf2[d] - n_rf[d]) < 1e-10);
    }
    roundtrip_ok = roundtrip_ok && (std::abs(q2 - q0) < 1e-8) && (std::abs(u2 - u0) < 1e-8);
  }
  check(roundtrip_ok, "frame_transform with -v inverts frame_transform with +v");
}

void test_zero_polarisation_intensity() {
  std::println("zero polarisation intensity...");
  const auto old_dir_cmf = Vec3d{0., 0., 1.};
  const auto new_dir_cmf = Vec3d{1., 0., 0.};
  for (const auto& velocity : {Vec3d{0., 0., 0.}, Vec3d{0., 0., 0.1 * CLIGHT}}) {
    const auto [direction, q, u, probability] = scatter_polarisation_to_rf(old_dir_cmf, new_dir_cmf, 1., 0., velocity);
    const auto expected_direction = angle_ab(new_dir_cmf, vec_scale(velocity, -1.));
    check(direction == expected_direction, "zero intensity keeps the correct direction in the rest frame");
    check(probability == 0. && probability * q == 0. && probability * u == 0.,
          "zero intensity gives finite zero contributions to all Stokes parameters");
  }
  [[maybe_unused]] const auto [direction, q, u, probability] =
      scatter_polarisation_to_rf(old_dir_cmf, new_dir_cmf, std::nextafter(1., 0.), 0., Vec3d{0., 0., 0.});
  check(probability > 0. && std::isfinite(q) && std::isfinite(u), "a small positive intensity keeps its contribution");
}

void test_meridian() {
  std::println("meridian frames...");
  rngstate_type rngstate{99002};
  const auto vec_dist = [](const Vec3d& vec_a, const Vec3d& vec_b) {
    return vec_len(Vec3d{vec_a[0] - vec_b[0], vec_a[1] - vec_b[1], vec_a[2] - vec_b[2]});
  };

  bool near_pole_orthogonal = true;
  for (const double pole : {-1., 1.}) {
    for (const double sin_polar : {1e-5, 1e-8, 1e-12}) {
      const auto dir = vec_norm(Vec3d{sin_polar, 0., pole});
      const auto [ref1, ref2] = meridian(dir);
      near_pole_orthogonal = near_pole_orthogonal && (std::abs(dot(ref1, dir)) < 1e-15) &&
                             (std::abs(vec_len(ref1) - 1.) < 1e-15) && (std::abs(dot(ref2, dir)) < 1e-15) &&
                             (std::abs(vec_len(ref2) - 1.) < 1e-15) && (std::abs(dot(ref1, ref2)) < 1e-15);
    }
  }
  check(near_pole_orthogonal, "meridian gives unit axes perpendicular to dir near both poles");

  bool theta_phi_matches = true;
  for (int trial = 0; trial < 100; trial++) {
    const double cos_theta = (2. * rng_uniform(rngstate)) - 1.;
    const double phi = rng_uniform(rngstate) * 2. * PI;
    const auto [dir, ref1_angles, ref2_angles] = dir_and_meridian_of_theta_phi(cos_theta, phi);
    const auto [ref1, ref2] = meridian(dir);
    theta_phi_matches =
        theta_phi_matches && (vec_dist(ref1, ref1_angles) < 1e-12) && (vec_dist(ref2, ref2_angles) < 1e-12);
  }
  check(theta_phi_matches, "dir_and_meridian_of_theta_phi agrees with meridian away from the poles");

  bool pole_limit_ok = true;
  for (const double pole : {-1., 1.}) {
    for (const double phi : {0., 1., 4.}) {
      const auto [ref1_near, ref2_near] =
          meridian(std::get<0>(dir_and_meridian_of_theta_phi(pole * std::cos(1e-7), phi)));
      [[maybe_unused]] const auto [dir_pole, ref1_pole, ref2_pole] = dir_and_meridian_of_theta_phi(pole, phi);
      pole_limit_ok =
          pole_limit_ok && (vec_dist(ref1_near, ref1_pole) < 1e-6) && (vec_dist(ref2_near, ref2_pole) < 1e-6);
    }
  }
  check(pole_limit_ok, "dir_and_meridian_of_theta_phi at a pole is the limit of meridian at the same phi");

  // With the observer frame, scatter_polarisation_to_rf gives the same q and u as meridian() away from a pole, and
  // at a pole it gives the limit at the same phi.
  const auto vel = Vec3d{0.1 * CLIGHT, -0.05 * CLIGHT, 0.07 * CLIGHT};
  const auto old_dir_cmf = vec_norm(Vec3d{0.3, -0.5, 0.8});
  const auto get_q_u = [&](const double cos_theta, const double phi, const bool use_observer_frame) {
    const auto [obsdir, ref1, ref2] = dir_and_meridian_of_theta_phi(cos_theta, phi);
    const auto meridian_rf = use_observer_frame ? std::optional<std::tuple<Vec3d, Vec3d>>{{ref1, ref2}} : std::nullopt;
    const auto [dir_rf, q_rf, u_rf, pn] =
        scatter_polarisation_to_rf(old_dir_cmf, angle_ab(obsdir, vel), 0.3, -0.2, vel, meridian_rf);
    return std::array<double, 2>{q_rf, u_rf};
  };
  bool observer_frame_ok = true;
  for (int trial = 0; trial < 100; trial++) {
    const double cos_theta = (1.98 * rng_uniform(rngstate)) - 0.99;
    const double phi = rng_uniform(rngstate) * 2. * PI;
    const auto q_u_default = get_q_u(cos_theta, phi, false);
    const auto q_u_observer = get_q_u(cos_theta, phi, true);
    observer_frame_ok = observer_frame_ok && (std::abs(q_u_default[0] - q_u_observer[0]) < 1e-10) &&
                        (std::abs(q_u_default[1] - q_u_observer[1]) < 1e-10);
  }
  for (const double pole : {-1., 1.}) {
    for (const double phi : {0., 1., 4.}) {
      const auto q_u_pole = get_q_u(pole, phi, true);
      const auto q_u_near = get_q_u(pole * std::cos(1e-7), phi, true);
      observer_frame_ok = observer_frame_ok && (std::abs(q_u_pole[0] - q_u_near[0]) < 1e-5) &&
                          (std::abs(q_u_pole[1] - q_u_near[1]) < 1e-5);
    }
  }
  check(observer_frame_ok, "scatter_polarisation_to_rf with the observer frame agrees with meridian and at a pole");
}

void test_random_sampling() {
  std::println("random sampling...");
  rngstate_type rngstate{31415};
  constexpr int nsamples = 1000000;
  double total = 0.;
  bool all_in_range = true;
  for (int n = 0; n < nsamples; n++) {
    const auto zrand = rng_uniform(rngstate);
    all_in_range = all_in_range && (zrand >= 0.) && (zrand < 1.);
    total += zrand;
  }
  check(all_in_range, "rng_uniform values are within [0, 1)");
  // standard error of the mean is 1/sqrt(12 N)
  check(std::abs((total / nsamples) - 0.5) < (6. / std::sqrt(12. * nsamples)), "rng_uniform mean is 0.5");

  double sum_mu = 0.;
  double sum_musquared = 0.;
  bool unit_vectors = true;
  for (int n = 0; n < nsamples; n++) {
    const auto dir = get_rand_isotropic_unitvec(rngstate);
    unit_vectors = unit_vectors && (std::abs(vec_len(dir) - 1.) < 1e-6);
    sum_mu += dir[2];
    sum_musquared += pow2(dir[2]);
  }
  check(unit_vectors, "get_rand_isotropic_unitvec returns unit vectors");
  check(std::abs(sum_mu / nsamples) < (6. / std::sqrt(3. * nsamples)), "isotropic <cos(theta)> is zero");
  check(std::abs((sum_musquared / nsamples) - (1. / 3.)) < 1e-3, "isotropic <cos^2(theta)> is 1/3");
}

void test_item_replaces_sample() {
  std::println("item_replaces_sample...");
  constexpr int nitems = 20;
  constexpr int nranks = 4;
  constexpr int npackets_per_rank = 50000;

  std::array<int, nitems> nsequences_with_final_sample_at_item{};
  for (int rank = 0; rank < nranks; rank++) {
    for (int packet_number = 0; packet_number < npackets_per_rank; packet_number++) {
      const std::uint64_t rank_and_packet_number = get_rank_and_packet_number_key(rank, packet_number);
      // the first item is always the sample (see the static_assert after item_replaces_sample())
      int sampled_item = 0;
      for (int item = 1; item < nitems; item++) {
        if (item_replaces_sample(item + 1, rank_and_packet_number)) {
          sampled_item = item;
        }
      }
      nsequences_with_final_sample_at_item[sampled_item]++;
    }
  }

  check_counts_of_equally_likely_outcomes(
      nsequences_with_final_sample_at_item, nranks * npackets_per_rank,
      "item_replaces_sample keeps each item with equal probability to within 6 sigma");
}

void test_sample_rpkt_emission() {
  std::println("sample_rpkt_emission...");
  // The test gives a separate RpktEmissionSample to sample_rpkt_emission(), so that every build tests the sample, also
  // with SAMPLE_RPKT_EMISSION false.
  Packet pkt{};
  pkt.type = TYPE_RPKT;
  pkt.number = 1234;
  RpktEmissionSample rpkt_emission_sample{};
  constexpr int nemissiontype_updates = 40;
  const std::uint64_t rank_and_packet_number = get_rank_and_packet_number_key(globals::my_rank, pkt.number);
  int sampled_emission_index = -1;
  Packet pkt_at_sampled_emission{};
  for (int emission_index = 0; emission_index < nemissiontype_updates; emission_index++) {
    // each emission has different values, so the values of the sample show which emission it holds
    pkt.emissiontype = emission_index;
    pkt.absorptiontype = -emission_index;
    pkt.absorptionfreq = 1e15 * (1 + emission_index);
    pkt.em_pos = {1e14 * emission_index, -2e14 * emission_index, 3e14 * emission_index};
    pkt.em_time = static_cast<float>(1e5 * (1 + emission_index));
    sample_rpkt_emission(rpkt_emission_sample, pkt);
    if (item_replaces_sample(emission_index + 1, rank_and_packet_number)) {
      sampled_emission_index = emission_index;
      pkt_at_sampled_emission = pkt;
    }
  }
  // The last check can find a sample that keeps the first emission or that changes at each emission. It can find these
  // errors only if the selected emission is not the first or the last emission.
  check(sampled_emission_index > 0 && sampled_emission_index < nemissiontype_updates - 1,
        "the test selects an emission that is not the first and not the last");
  check(rpkt_emission_sample.nemissiontype_updates == nemissiontype_updates,
        "sample_rpkt_emission counts each r-packet emission");
  check(rpkt_emission_sample.emissiontype == pkt_at_sampled_emission.emissiontype &&
            rpkt_emission_sample.absorptiontype == pkt_at_sampled_emission.absorptiontype &&
            rpkt_emission_sample.absorptionfreq == static_cast<float>(pkt_at_sampled_emission.absorptionfreq) &&
            rpkt_emission_sample.em_pos[0] == static_cast<float>(pkt_at_sampled_emission.em_pos[0]) &&
            rpkt_emission_sample.em_pos[1] == static_cast<float>(pkt_at_sampled_emission.em_pos[1]) &&
            rpkt_emission_sample.em_pos[2] == static_cast<float>(pkt_at_sampled_emission.em_pos[2]) &&
            rpkt_emission_sample.em_time == pkt_at_sampled_emission.em_time,
        "sample_rpkt_emission keeps the values of the emission that item_replaces_sample selects");
}

void test_kappagrey_from_Ye() {
  constexpr std::array Ye_upper{0.10F, 0.15F, 0.20F, 0.25F, 0.30F, 0.35F};
  constexpr std::array kappa{19.5, 32.2, 22.3, 5.6, 5.36, 3.3, 0.96};
  for (size_t i = 0; i < Ye_upper.size(); i++) {
    check(grid::get_kappagrey_from_Ye(std::nextafter(Ye_upper[i], 0.F)) == kappa[i],
          "The electron fraction below the upper limit selects the current row.");
    check(grid::get_kappagrey_from_Ye(Ye_upper[i]) == kappa[i],
          "The electron fraction at the upper limit selects the current row.");
    check(grid::get_kappagrey_from_Ye(std::nextafter(Ye_upper[i], 1.F)) == kappa[i + 1],
          "The electron fraction above the upper limit selects the next row.");
  }
}

void test_planck() {
  std::println("Planck function integrals...");
  const double temperature = 6000.;
  // the frequency range covers x = h nu / k T from ~1e-7 to past the series cutoff, i.e. effectively 0 to infinity
  const double total = radfield::calculate_planck_integral(temperature, 1e8, 1e25, false);
  // tolerance covers the (mixed-vintage) physical constants rather than the numerics
  check_close(total, STEBO * pow4(temperature) / PI, 1e-3,
              "full-range Planck integral matches the Stefan-Boltzmann law");

  const double nu_split = 5.879e10 * temperature;  // Wien peak
  const double part_a = radfield::calculate_planck_integral(temperature, 1e8, nu_split, false);
  const double part_b = radfield::calculate_planck_integral(temperature, nu_split, 1e25, false);
  check_close(part_a + part_b, total, 1e-12, "Planck integrals over adjacent ranges are additive");

  const double nu_bar = radfield::calculate_planck_integral(temperature, 1e8, 1e25, true) / total;
  // full-range intensity-weighted mean frequency: <nu> = (k T / h) * 4 zeta(5) / zeta(4) = 3.832229... k T / h,
  // the same constant that radfield::set_params_fullspec() uses to convert nu_bar into T_R
  constexpr double zeta4 = 1.08232323371114;
  constexpr double zeta5 = 1.03692775514337;
  check_close(nu_bar, KB * temperature / H * 4. * zeta5 / zeta4, 1e-6,
              "intensity-weighted mean frequency of the full Planck spectrum");

  // the reference integrals come from a calculation with 30 or more digits
  struct PlanckBin {
    double x_low;
    double x_high;
    double integral_x3_over_expm1_x;
    double integral_x4_over_expm1_x;
  };
  const double nu_over_x = KB * temperature / H;
  constexpr auto planck_bins = std::to_array<PlanckBin>({
      {
          .x_low = 0.002,
          .x_high = 0.004,
          .integral_x3_over_expm1_x = 1.8636683199996775e-8,
          .integral_x4_over_expm1_x = 5.9900855999988667e-11,
      },
      {
          .x_low = 0.012,
          .x_high = 0.1,
          .integral_x3_over_expm1_x = 3.2042656801521083e-4,
          .integral_x4_over_expm1_x = 2.4008727994836471e-5,
      },
      {
          .x_low = 0.0144,
          .x_high = 0.0164,
          .integral_x3_over_expm1_x = 4.7132845585976464e-7,
          .integral_x4_over_expm1_x = 7.2787550072364121e-9,
      },
      {
          .x_low = 0.3,
          .x_high = 0.302,
          .integral_x3_over_expm1_x = 1.5529752356093383e-4,
          .integral_x4_over_expm1_x = 4.6744871370527334e-5,
      },
      {
          .x_low = 0.002,
          .x_high = 2.,
          .integral_x3_over_expm1_x = 1.1763425939423306,
          .integral_x4_over_expm1_x = 1.6475709468675444,
      },
      {
          .x_low = 2.,
          .x_high = 2.1,
          .integral_x3_over_expm1_x = 0.12727031645485118,
          .integral_x4_over_expm1_x = 0.26093763302268627,
      },
      {
          .x_low = 5.,
          .x_high = 6.,
          .integral_x3_over_expm1_x = 0.68596322250035561,
          .integral_x4_over_expm1_x = 3.7467987344922095,
      },
      {
          .x_low = 99.,
          .x_high = 100.,
          .integral_x3_over_expm1_x = 6.2813361936692392e-38,
          .integral_x4_over_expm1_x = 6.2449307820043470e-36,
      },
      {
          .x_low = 0.002,
          .x_high = 4.,
          .integral_x3_over_expm1_x = 3.8770541588665274,
          .integral_x4_over_expm1_x = 9.7186952055460973,
      },
      {
          .x_low = 0.5,
          .x_high = 4.,
          .integral_x3_over_expm1_x = 3.8426807044905182,
          .integral_x4_over_expm1_x = 9.7059788666169638,
      },
  });
  for (const auto& [x_low, x_high, integral_x3_over_expm1_x, integral_x4_over_expm1_x] : planck_bins) {
    const double nu_low = x_low * nu_over_x;
    const double nu_high = x_high * nu_over_x;
    check_close(radfield::calculate_planck_integral(temperature, nu_low, nu_high, false),
                2. * H * pow4(nu_over_x) / pow2(CLIGHT) * integral_x3_over_expm1_x, 1e-12,
                "the Planck integral of a bin matches the reference");
    check_close(radfield::calculate_planck_integral(temperature, nu_low, nu_high, true),
                2. * H * pow5(nu_over_x) / pow2(CLIGHT) * integral_x4_over_expm1_x, 1e-12,
                "the integral of nu times the Planck function over a bin matches the reference");
  }

  // bin 0 of the presets. From 90000 K to 250000 K, its mean frequency changes by only 1e-5 to 3e-5 of its value for a
  // change of 1 in ln(T_R), so the fit of T_R needs a mean frequency that increases with T_R
  constexpr double nu_low_bin0 = CLIGHT / 40000e-8;
  constexpr double nu_high_bin0 = nu_low_bin0 + (((CLIGHT / 1085e-8) - nu_low_bin0) / 255);
  double previous_nu_bar_bin0 = 0.;
  bool nu_bar_bin0_increases = true;
  for (int T_R_step = 0; T_R_step <= 1000; T_R_step++) {
    const double T_R = 90000. + (160. * T_R_step);
    const double nu_bar_bin0 = radfield::calculate_planck_integral(T_R, nu_low_bin0, nu_high_bin0, true) /
                               radfield::calculate_planck_integral(T_R, nu_low_bin0, nu_high_bin0, false);
    nu_bar_bin0_increases = nu_bar_bin0_increases && (nu_bar_bin0 > previous_nu_bar_bin0);
    previous_nu_bar_bin0 = nu_bar_bin0;
  }
  check(nu_bar_bin0_increases, "the Planck mean frequency of a bin at small x increases with T_R");
}

void test_nuclide_names() {
  std::println("Nuclide names...");
  check(decay::get_nucstring_z("Ni56") == 28 && decay::get_nucstring_a("Ni56") == 56, "Ni56 has Z=28 and A=56");
  check(decay::get_nucstring_z("ni56") == 28 && decay::get_nucstring_z("NI56") == 28,
        "the case of a nuclide name has no effect");
  check(decay::get_nucstring_z("n1") == 0 && decay::get_nucstring_z("N1") == 0, "n1 and N1 are the neutron");
  check(decay::get_nucstring_z("n14") == 7 && decay::get_nucstring_z("N14") == 7, "n14 and N14 are nitrogen");
}

void test_bateman() {
  std::println("Bateman decay chain solutions...");
  const double lambda_a = 1. / (8.80 * DAY);  // Ni56-like
  const double lambda_b = 1. / (113.7 * DAY);  // Co56-like
  const double time = 30. * DAY;
  const double initabund = 2.5;

  check_close(decay::calculate_decaychain(initabund, std::array{lambda_a}, time, false),
              initabund * std::exp(-lambda_a * time), 1e-14, "single-nuclide chain reduces to exponential decay");

  // daughter abundance of a two-step chain: N_b(t) = N_a(0) lambda_a / (lambda_b - lambda_a) (e^-l_a t - e^-l_b t)
  const double nb_analytic =
      initabund * lambda_a / (lambda_b - lambda_a) * (std::exp(-lambda_a * time) - std::exp(-lambda_b * time));
  check_close(decay::calculate_decaychain(initabund, std::array{lambda_a, lambda_b}, time, false), nb_analytic, 1e-12,
              "two-step chain matches the analytic Bateman solution");

  check_close(decay::calculate_decaychain(initabund, std::array{lambda_a, 0.}, 1000. * 8.80 * DAY, false), initabund,
              1e-12, "a stable daughter eventually accumulates the whole initial abundance");

  // The expansion-factor mode weights each decay by t'/t for the adiabatic loss since it happened,
  // so for a single decay into a stable sink it is the closed form of
  // integral_0^t lambda N_0 exp(-lambda t') (t'/t) dt'. It is positive for every lambda*t > 0:
  // adiabatic losses cannot remove more energy than the decay released.
  for (const double x : {0.5, 3.4, 1e4}) {
    const double weighted_decaycount = (-std::expm1(-x) / x) - std::exp(-x);
    check_close(decay::calculate_decaychain(initabund, std::array{lambda_a, 0.}, x / lambda_a, true),
                initabund * weighted_decaycount, 1e-12,
                "expansion factor is the energy-weighted decay count of a chain into a stable sink");
  }

  // Below x of about 1e-3 the closed form is itself a difference of two quantities near one and
  // loses accuracy as epsilon/x, so compare against its series x/2 - x^2/3 instead. The value must
  // stay above zero, so that a long-lived nuclide keeps its contribution to the initial temperature.
  for (const double x : {1e-9, 1e-7, 1e-5}) {
    check_close(decay::calculate_decaychain(initabund, std::array{lambda_a, 0.}, x / lambda_a, true),
                initabund * ((x / 2.) - (x * x / 3.)), 1e-5, "expansion factor at small lambda*timediff");
  }

  // and it is finite at the endpoint, where both forms divide by x
  check_close(decay::calculate_decaychain(initabund, std::array{lambda_a, 0.}, 0., true), 0., 1e-12,
              "expansion factor is zero when no time has elapsed");
}

void test_compton() {
  std::println("Compton scattering cross sections...");

  // reference: the standard Klein-Nishina total cross section, sigma = 2 pi r_e^2 * {...}, with 2 pi r_e^2 = 3/4
  // sigma_T
  const auto sigma_kleinnishina_total = [](const double x) -> double {
    return 0.75 * SIGMA_T *
           ((((1. + x) / pow3(x)) * (((2. * x * (1. + x)) / (1. + (2. * x))) - std::log1p(2. * x))) +
            (std::log1p(2. * x) / (2. * x)) - ((1. + (3. * x)) / pow2(1. + (2. * x))));
  };

  bool total_matches = true;
  for (const double x : {0.05, 0.2, 1., 5.}) {
    const double sigma_partial_full = gammapkt::sigma_compton_partial(x, 1. + (2. * x));
    total_matches = total_matches && (std::abs(sigma_partial_full - sigma_kleinnishina_total(x)) <=
                                      (1e-10 * sigma_kleinnishina_total(x)));
  }
  check(total_matches, "sigma_compton_partial over the full energy-loss range matches the Klein-Nishina formula");

  bool inversion_ok = true;
  for (const double x : {0.05, 1., 5.}) {
    for (const double zrand : {0.1, 0.5, 0.9}) {
      const double f = gammapkt::choose_f(x, zrand);
      const double fraction = gammapkt::sigma_compton_partial(x, f) / gammapkt::sigma_compton_partial(x, 1. + (2. * x));
      inversion_ok = inversion_ok && (std::abs(fraction - zrand) < 2e-4);
    }
  }
  check(inversion_ok, "choose_f inverts the partial Compton cross section to the solver tolerance");

  // the closed form loses digits to cancellation and is accurate to about 2e-9 at the crossover
  check_close(gammapkt::meanf_sigma(THOMSON_LIMIT * (1. - 1e-12)), gammapkt::meanf_sigma(THOMSON_LIMIT * (1. + 1e-12)),
              1e-8, "meanf_sigma is continuous across the Taylor-series/closed-form crossover");
}

void test_compton_distribution_independent() {
  std::println("Compton distribution and energy transfer against angular quadrature...");
  constexpr int angle_count = 16384;
  constexpr int sample_count = 2048;
  // The largest errors here are 2e-7 (estimator), 8e-5 (quantile), and 2e-6 (mean energy transfer).
  for (const double photon_energy_over_rest_mass : {0.05, 0.2, 1., 5., 20.}) {
    // The differential cross section uses the scattering angle, independently of the inverse sampler.
    const auto differential_cross_section = [&](const double cos_scatter_angle) {
      const double energy_ratio = 1. / (1. + (photon_energy_over_rest_mass * (1. - cos_scatter_angle)));
      return (3. / 8.) * SIGMA_T * pow2(energy_ratio) *
             (energy_ratio + (1. / energy_ratio) - 1. + pow2(cos_scatter_angle));
    };
    double total_cross_section = 0.;
    double energy_transfer_cross_section = 0.;
    for (int angle_index = 0; angle_index < angle_count; angle_index++) {
      const double cos_scatter_angle = -1. + ((angle_index + 0.5) * 2. / angle_count);
      const double cross_section = differential_cross_section(cos_scatter_angle) * 2. / angle_count;
      const double energy_ratio = 1. / (1. + (photon_energy_over_rest_mass * (1. - cos_scatter_angle)));
      total_cross_section += cross_section;
      energy_transfer_cross_section += cross_section * (1. - energy_ratio);
    }
    check_close(gammapkt::meanf_sigma(photon_energy_over_rest_mass), energy_transfer_cross_section, 2e-6,
                "the Compton estimator agrees with independent angular quadrature");
    for (const double cumulative_probability : {0.01, 0.1, 0.5, 0.9, 0.99}) {
      const double loss_factor = gammapkt::choose_f(photon_energy_over_rest_mass, cumulative_probability);
      const double cos_scatter_angle_min = 1. - ((loss_factor - 1.) / photon_energy_over_rest_mass);
      double partial_cross_section = 0.;
      const double angle_width = (1. - cos_scatter_angle_min) / angle_count;
      for (int angle_index = 0; angle_index < angle_count; angle_index++) {
        const double cos_scatter_angle = cos_scatter_angle_min + ((angle_index + 0.5) * angle_width);
        partial_cross_section += differential_cross_section(cos_scatter_angle) * angle_width;
      }
      check(std::abs((partial_cross_section / total_cross_section) - cumulative_probability) < 2e-4,
            "the Compton quantile agrees with the independent angular distribution");
    }
    double sampled_energy_loss = 0.;
    for (int sample_index = 0; sample_index < sample_count; sample_index++) {
      const double cumulative_probability = (sample_index + 0.5) / sample_count;
      const double loss_factor = gammapkt::choose_f(photon_energy_over_rest_mass, cumulative_probability);
      sampled_energy_loss += 1. - (1. / loss_factor);
    }
    check_close(sampled_energy_loss / sample_count, energy_transfer_cross_section / total_cross_section, 2e-5,
                "the mean sampled Compton energy transfer agrees with the deposition estimator");
  }
}

void test_rad_deexcitation() {
  std::println("radiative deexcitation rate coefficient...");
  const double epsilon_trans = 2. * EV;
  const float einstein_A = 1e7;
  const double upperstatweight = 3.;
  const double lowerstatweight = 1.;
  const double t_current = 20. * DAY;

  check(rad_deexcitation_ratecoeff(epsilon_trans, einstein_A, upperstatweight, lowerstatweight, 0., 0., t_current) ==
            einstein_A,
        "radiative deexcitation is the Einstein A coefficient in the optically thin limit");

  // in the optically thick limit the escape probability is 1 / tau, and tau is proportional to the lower population
  const auto ratecoeff_thick = [&](const double nnlower) {
    return rad_deexcitation_ratecoeff(epsilon_trans, einstein_A, upperstatweight, lowerstatweight, 0., nnlower,
                                      t_current);
  };
  check(ratecoeff_thick(1e8) < 1e-6 * einstein_A, "the self-absorbed test point is optically thick");
  check_close(ratecoeff_thick(2e8) / ratecoeff_thick(1e8), 0.5, 1e-12,
              "radiative deexcitation in the optically thick limit is inversely proportional to the lower population");

  check(rad_deexcitation_ratecoeff(epsilon_trans, einstein_A, upperstatweight, lowerstatweight, 1e8, 0., t_current) ==
            einstein_A,
        "radiative deexcitation is the Einstein A coefficient for inverted populations");
}

// midpoint integral of the energy-weighted free-bound emissivity from the threshold, with steps of delta_nu
auto get_emissivity_integral_below(const std::span<const float> photoion_xs, const double nu_threshold, const float T_e,
                                   const double delta_nu, const double nu_minus_nu_threshold_max) -> double {
  double emissivity_integral = 0.;
  for (int step = 0; step * delta_nu < nu_minus_nu_threshold_max; step++) {
    const double nu_minus_nu_threshold_low = step * delta_nu;
    const double nu_minus_nu_threshold_high = std::min((step + 1) * delta_nu, nu_minus_nu_threshold_max);
    const double nu_minus_nu_threshold = 0.5 * (nu_minus_nu_threshold_low + nu_minus_nu_threshold_high);
    const double nu = nu_threshold + nu_minus_nu_threshold;
    emissivity_integral += photoionisation_crosssection_fromtable(photoion_xs, nu_threshold, nu) * pow3(nu) *
                           std::exp(-HOVERKB * nu_minus_nu_threshold / T_e) *
                           (nu_minus_nu_threshold_high - nu_minus_nu_threshold_low);
  }
  return emissivity_integral;
}

void set_photoionisation_table_grid(const int point_count, const double nu_over_edge_step,
                                    const bool use_v2_grid = true) {
  globals::NPHIXSPOINTS = point_count;
  globals::NPHIXSNUINCREMENT = nu_over_edge_step;
  set_phixs_integration_range(use_v2_grid);
}

void test_continuum_quantiles_structured_table() {
  std::println("free-bound quantiles of a table with structure against a fine integral...");
  set_photoionisation_table_grid(100, 0.03);
  // The cross-section is zero at the threshold and has a resonance.
  std::vector<float> photoion_xs(globals::NPHIXSPOINTS, 1e-18F);
  std::fill_n(photoion_xs.begin(), 10, 0.F);
  photoion_xs[50] = 1e-15F;
  constexpr double nu_threshold = 13.6 * EV / H;
  const double nu_table_step = nu_threshold * globals::NPHIXSNUINCREMENT;
  // At 100 K, the table step is 47 times the thermal width.
  for (const float T_e : {100.F, 1000.F, 10000.F, 100000.F}) {
    // a maximum step of 0.005 times the thermal width and a minimum of 1000 steps in each table interval
    const double delta_nu = nu_table_step / std::max(1000., std::ceil(200. * HOVERKB * nu_table_step / T_e));
    const double emissivity_total = get_emissivity_integral_below(photoion_xs, nu_threshold, T_e, delta_nu,
                                                                  nu_threshold * (last_phixs_nuovernuedge - 1.));
    for (const double cumulative_probability : {0., 0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999}) {
      const double sampled_nu =
          get_continuum_nu_from_cumulative_probability(nu_threshold, T_e, photoion_xs, cumulative_probability);
      check(sampled_nu >= nu_threshold && sampled_nu <= nu_threshold * last_phixs_nuovernuedge * (1. + 1e-15),
            "the free-bound quantile is inside the table");
      const double integral_probability =
          get_emissivity_integral_below(photoion_xs, nu_threshold, T_e, delta_nu, sampled_nu - nu_threshold) /
          emissivity_total;
      // the largest difference here is 7e-7, and it comes from the midpoint integral
      check(std::abs(integral_probability - cumulative_probability) < 3e-6,
            "the free-bound quantile agrees with the integral of the emissivity");
    }
    constexpr int first_table_interval_with_emission = PHIXS_CLASSIC_NO_INTERPOLATION ? 10 : 9;
    check_close(get_continuum_nu_from_cumulative_probability(nu_threshold, T_e, photoion_xs, 0.),
                nu_threshold * (1. + (first_table_interval_with_emission * globals::NPHIXSNUINCREMENT)), 1e-12,
                "the zero quantile is the lowest frequency with emission");
  }
}

void test_continuum_quantiles_zero_at_table_point() {
  std::println("free-bound quantiles where the cross-section is zero at one end of a table interval...");
  set_photoionisation_table_grid(2, 0.03);
  constexpr double nu_threshold = 13.6 * EV / H;
  const double nu_table_step = nu_threshold * globals::NPHIXSNUINCREMENT;
  // With the linear interpolation, the emissivity is zero at one end of the table interval, and the integral is
  // flat there.
  for (const bool zero_at_upper_point : {true, false}) {
    if (PHIXS_CLASSIC_NO_INTERPOLATION && !zero_at_upper_point) {
      continue;  // the classic cross-section of this table is zero
    }
    const std::vector<float> photoion_xs{zero_at_upper_point ? 1e-18F : 0.F, zero_at_upper_point ? 0.F : 1e-18F};
    for (const float T_e : {1000.F, 10000.F, 100000.F}) {
      const double delta_nu = nu_table_step / 200000.;
      const double emissivity_total =
          get_emissivity_integral_below(photoion_xs, nu_threshold, T_e, delta_nu, nu_table_step);
      for (const double cumulative_probability : {1e-9, 1e-6, 0.5, 0.99, 0.999999, 1. - 1e-9}) {
        const double sampled_nu =
            get_continuum_nu_from_cumulative_probability(nu_threshold, T_e, photoion_xs, cumulative_probability);
        const double integral_probability =
            get_emissivity_integral_below(photoion_xs, nu_threshold, T_e, delta_nu, sampled_nu - nu_threshold) /
            emissivity_total;
        check(std::abs(integral_probability - cumulative_probability) < 1e-10,
              "the free-bound quantile agrees with the integral where the emissivity has a "
              "zero");
      }
    }
  }
}

void test_continuum_quantiles_small_step() {
  set_photoionisation_table_grid(2, 1.12e-16);
  constexpr std::array photoion_xs{1e-18F, 1e-18F};
  constexpr double nu_threshold = 1e15;
  check(phixs_interval_count == 1, "A table with two points has one interval for a small step.");
  for (const double probability : {0., 0.43, 1.}) {
    const auto nu = get_continuum_nu_from_cumulative_probability(nu_threshold, 8000.F, photoion_xs, probability);
    check(nu >= nu_threshold && nu <= nu_threshold + (nu_threshold * globals::NPHIXSNUINCREMENT),
          "The sample stays in the interval of the table.");
  }
}

void test_continuum_quantiles_range_below_last_table_point() {
  std::println("free-bound quantiles of a table with points above the upper limit of the range...");
  // the table of phixsdata.txt without phixsdata_v2.txt: the range ends at table point 90 of 100
  set_photoionisation_table_grid(100, 0.1, false);
  check(phixs_interval_count == 90 && last_phixs_nuovernuedge == 10., "The classic grid stops at ten times nu_edge.");
  // A sampler that uses the points above the range gives almost all samples there.
  std::vector<float> photoion_xs(globals::NPHIXSPOINTS, 1e-18F);
  std::fill(photoion_xs.begin() + 91, photoion_xs.end(), 1e-6F);
  constexpr double nu_threshold = 13.6 * EV / H;
  constexpr float T_e = 100000.F;
  const double delta_nu = nu_threshold * globals::NPHIXSNUINCREMENT / 1000.;
  const double emissivity_total = get_emissivity_integral_below(photoion_xs, nu_threshold, T_e, delta_nu,
                                                                nu_threshold * (last_phixs_nuovernuedge - 1.));
  for (const double cumulative_probability : {0.001, 0.5, 0.999, 1. - 1e-9, 1.}) {
    const double sampled_nu =
        get_continuum_nu_from_cumulative_probability(nu_threshold, T_e, photoion_xs, cumulative_probability);
    check(sampled_nu >= nu_threshold && sampled_nu <= nu_threshold * last_phixs_nuovernuedge * (1. + 1e-15),
          "the free-bound quantile is inside the range");
    const double integral_probability =
        get_emissivity_integral_below(photoion_xs, nu_threshold, T_e, delta_nu, sampled_nu - nu_threshold) /
        emissivity_total;
    // the largest difference here is 1.2e-10
    check(std::abs(integral_probability - cumulative_probability) < 1e-8,
          "the free-bound quantile agrees with the integral of the emissivity up to the end of the range");
  }
}

void test_continuum_distribution_independent() {
  std::println("free-bound distribution against an analytic integral...");
  constexpr double nu_threshold = 13.6 * EV / H;
  for (const int table_point_count : {20, 100}) {
    set_photoionisation_table_grid(table_point_count, 0.03);
    const std::vector<float> photoion_xs(table_point_count, 1e-18F);
    for (const float T_e : {500.F, 1000.F, 3000.F, 10000.F, 50000.F}) {
      const double thermal_width = T_e / HOVERKB;
      const double threshold_over_thermal_width = nu_threshold / thermal_width;
      // This is the analytic tail integral of (h nu / kT)^3 exp(-h (nu - nu_threshold) / kT).
      const auto emissivity_tail = [&](const double thermal_offset) {
        const double frequency_over_thermal_width = threshold_over_thermal_width + thermal_offset;
        return std::exp(-thermal_offset) *
               (pow3(frequency_over_thermal_width) + (3. * pow2(frequency_over_thermal_width)) +
                (6. * frequency_over_thermal_width) + 6.);
      };
      const double thermal_offset_max = threshold_over_thermal_width * (last_phixs_nuovernuedge - 1.);
      const double emissivity_total = emissivity_tail(0.) - emissivity_tail(thermal_offset_max);
      for (const double cumulative_probability : {0.001, 0.01, 0.1, 0.5, 0.9, 0.99, 0.999, 1.}) {
        const double sampled_nu =
            get_continuum_nu_from_cumulative_probability(nu_threshold, T_e, photoion_xs, cumulative_probability);
        const double thermal_offset = (sampled_nu - nu_threshold) / thermal_width;
        const double analytic_probability = (emissivity_tail(0.) - emissivity_tail(thermal_offset)) / emissivity_total;
        // the largest error here is 2e-14, and it comes from the rounding
        check(std::abs(analytic_probability - cumulative_probability) < 1e-12,
              "the free-bound quantile agrees with the analytic energy-weighted distribution");
        check(sampled_nu >= nu_threshold && sampled_nu <= nu_threshold * last_phixs_nuovernuedge * (1. + 1e-15),
              "the free-bound quantile is inside the table");
      }
      check(get_continuum_nu_from_cumulative_probability(nu_threshold, T_e, photoion_xs, 0.) == nu_threshold,
            "the zero quantile is the continuum threshold");
    }
  }
}

void test_phixs_table_lookup() {
  std::println("photoionisation cross-section table lookup...");
  set_photoionisation_table_grid(10, 0.1);

  std::vector<float> photoion_xs(globals::NPHIXSPOINTS);
  for (int i = 0; i < globals::NPHIXSPOINTS; i++) {
    photoion_xs[i] = static_cast<float>((i + 1) * 1e-18);
  }
  const double nu_edge = 3e15;

  check(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu_edge * 0.99) == 0.,
        "cross section is zero below the threshold");

  // With interpolation, fast maths can move the table position at the threshold to either side of zero.
  check(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu_edge) == photoion_xs[0],
        "the cross section at the threshold equals the first table value");
  if constexpr (PHIXS_CLASSIC_NO_INTERPOLATION) {
    check(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu_edge * (1. + 0.25)) == photoion_xs[2],
          "classic mode truncates to the nearest lower table point");
    // The last frequencies below the upper limit all lie in the last interval.
    bool reads_last_interval = true;
    const double nu_out_bound = nu_edge * (1 + (globals::NPHIXSNUINCREMENT * globals::NPHIXSPOINTS));
    double nu = nu_out_bound * (1. - 1e-13);
    while (nu < nu_out_bound) {
      const auto sigma = photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu);
      reads_last_interval = reads_last_interval && (sigma == photoion_xs.back());
      nu = std::nextafter(nu, nu_out_bound);
    }
    check(reads_last_interval, "classic mode gives the last cross section just below the upper limit");
  } else {
    check_close(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu_edge * (1. + 1e-9)), photoion_xs[0],
                1e-6, "cross section just above the threshold is the first table point");
    check_close(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu_edge * (1. + 0.05)),
                0.5 * (photoion_xs[0] + photoion_xs[1]), 1e-6, "cross section is interpolated between table points");
  }

  // above the tabulated range, the cross section falls as nu^-3 and continues from the last table point.
  // Classic mode ends the table at the upper edge of the last bin, and the other modes at the last point
  const double nu_table_end = PHIXS_CLASSIC_NO_INTERPOLATION
                                  ? nu_edge * (1. + (globals::NPHIXSNUINCREMENT * globals::NPHIXSPOINTS))
                                  : nu_edge * last_phixs_nuovernuedge;
  check_close(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, nu_table_end * (1. + 1e-9)),
              photoion_xs[globals::NPHIXSPOINTS - 1], 1e-6, "cross section is continuous at the end of the table");
  check_close(photoionisation_crosssection_fromtable(photoion_xs, nu_edge, 4. * nu_edge) /
                  photoionisation_crosssection_fromtable(photoion_xs, nu_edge, 8. * nu_edge),
              8., 1e-6, "cross section above the tabulated range is proportional to nu^-3");
}

void test_closest_transition_randomised() {
  std::println("closest_transition against a reference implementation...");
  rngstate_type rngstate{777};

  std::vector<double> linelist_nu(500);
  for (auto& nu : linelist_nu) {
    nu = 1e14 + (rng_uniform(rngstate) * 1e15);
  }
  std::ranges::sort(linelist_nu, std::ranges::greater{});

  bool all_match = true;
  for (int trial = 0; trial < 1000; trial++) {
    const double nu_cmf = 0.5e14 + (rng_uniform(rngstate) * 1.2e15);
    // reference: the first (bluest) line with nu_line <= nu_cmf, or -1 if none
    int expected = -1;
    for (int i = 0; i < std::ssize(linelist_nu); i++) {
      if (linelist_nu[i] <= nu_cmf) {
        expected = i;
        break;
      }
    }
    all_match = all_match && (closest_transition(nu_cmf, -1, linelist_nu) == expected);
  }
  check(all_match, "closest_transition matches a linear-scan reference for random frequencies");
}

void test_recombination_rate_rows() {
  std::println("tabulated recombination rates...");
  {
    std::istringstream table{"3 -1 1e-12\n4 -1 9e-12\n5 -1 1e-12\n26 4 0\n"};
    const auto rates = read_recombination_rate_rows(table, 26, 4, 3, 4.);
    check(rates && rates->first == -1. && rates->second == 9e-12,
          "an exact temperature uses its own rates and keeps the unavailable low-n value");
    std::string next_ion;
    check(get_noncommentline(table, next_ion) && next_ion == "26 4 0", "the read consumes all rows of the ion");
  }
  {
    std::istringstream table{"5 6 8\n3 2 4\n"};
    const auto rates = read_recombination_rate_rows(table, 26, 4, 2, 4.);
    check(rates && rates->first == 4. && rates->second == 6., "interpolation accepts rows in either order");
  }
  {
    std::istringstream table{"4 2 9"};
    const auto rates = read_recombination_rate_rows(table, 26, 4, 1, 4.);
    check(rates && rates->first == 2. && rates->second == 9., "one exact row supplies both rates");
  }
  for (const double log_Te : {2., 6.}) {
    std::istringstream table{"3 2 4\n5 6 8\n"};
    check(!read_recombination_rate_rows(table, 26, 4, 2, log_Te), "a temperature outside the table has no rates");
  }
  const double log_Te = std::log10(6000.);
  for (const double log_Te_row : {std::nextafter(log_Te, 0.), std::nextafter(log_Te, 10.), 3.778151250383644}) {
    std::istringstream table{std::format("{:.17g} -1 9e-12", log_Te_row)};
    const auto rates = read_recombination_rate_rows(table, 26, 4, 1, log_Te);
    check(rates && rates->first == -1. && rates->second == 9e-12,
          "small rounding differences in the temperature keep an exact match");
  }
  std::istringstream nearby_table{std::format("{:.17g} -1 9e-12", log_Te + 1e-10)};
  check(!read_recombination_rate_rows(nearby_table, 26, 4, 1, log_Te),
        "a distinct nearby temperature still needs interpolation");
}

void test_input_helpers() {
  std::println("input parsing helpers...");
  check(lineiscommentonly(""), "empty line is comment-only");
  check(lineiscommentonly("   \t"), "whitespace line is comment-only");
  check(lineiscommentonly("# a comment"), "hash line is comment-only");
  check(lineiscommentonly("   # indented comment"), "indented hash line is comment-only");
  check(!lineiscommentonly("1 2 3"), "data line is not comment-only");
  check(!lineiscommentonly("1 2 3 # trailing comment"), "data line with trailing comment is not comment-only");
  for (const auto* text : {"# header\n\n1 2 3", "# header\n\n1 2 3\n"}) {
    std::istringstream input(text);
    std::string line;
    check(get_noncommentline(input, line) && line == "1 2 3", "the last data row needs no final newline");
    check(!get_noncommentline(input, line) && line.empty(), "a failed read clears the previous row");
    check(!get_noncommentline(input, line) && line.empty(), "a repeated failed read keeps the row empty");
  }
}

void test_parse_next_token() {
  std::println("parse_next_token...");
  {
    auto remainder = std::string_view{"  42\t-7 +5  "};
    int i = 0;
    check(parse_next_token(remainder, i) && i == 42, "int token with leading whitespace");
    check(parse_next_token(remainder, i) && i == -7, "negative int token after tab");
    check(parse_next_token(remainder, i) && i == 5, "leading plus sign accepted");
    check(!parse_next_token(remainder, i) && i == 5, "trailing whitespace has no token and value is untouched");
  }
  {
    auto remainder = std::string_view{};
    int i = -99;
    check(!parse_next_token(remainder, i), "empty line has no token");
  }
  {
    auto remainder = std::string_view{"12abc 3"};
    int i = -99;
    check(!parse_next_token(remainder, i) && remainder == "12abc 3",
          "token with trailing junk is rejected and not consumed");
  }
  {
    auto remainder = std::string_view{"+-0"};
    int i = -99;
    check(!parse_next_token(remainder, i), "+-0 is rejected");
  }
  {
    auto remainder = std::string_view{"3000000000"};
    int i = -99;
    check(!parse_next_token(remainder, i), "int overflow is rejected");
  }
  {
    auto remainder = std::string_view{"1.5e3 -2.5 +0.25"};
    double d = 0.;
    check(parse_next_token(remainder, d) && d == 1500., "double token in exponent notation");
    check(parse_next_token(remainder, d) && d == -2.5, "negative double token");
    check(parse_next_token(remainder, d) && d == 0.25, "double token with leading plus sign");
  }
  for (const auto* const token : {"nan", "inf", "-inf", "NAN"}) {
    auto remainder = std::string_view{token};
    double d = 0.;
    check(!parse_next_token(remainder, d), "nan and inf spellings are rejected");
  }
  {
    // packets*.out holds "nan" in the emission positions of a packet that never emitted, and the fields
    // after it must still be read.
    const auto row = std::format("{:g} {:g} {} {}", NAN, -NAN, 12, 3);
    auto remainder = std::string_view{row};
    double d = 0.;
    check(parse_next_token<true>(remainder, d) && std::isnan(d), "nan token is a value");
    check(parse_next_token<true>(remainder, d) && std::isnan(d), "negative nan token is a value");
    int i = -99;
    check(parse_next_token<true>(remainder, i) && i == 12, "the field after a nan field is read");
    check(parse_next_token<true>(remainder, i) && i == 3, "the last field of the row is read");
  }
  for (const auto* const token : {"inf", "-inf", "INF"}) {
    auto remainder = std::string_view{token};
    double d = -99.;
    check(!parse_next_token<true>(remainder, d), "an inf spelling is rejected even where a nan is a value");
  }
  {
    auto remainder = std::string_view{"nanx"};
    double d = -99.;
    check(!parse_next_token<true>(remainder, d), "a nan token with trailing junk is still rejected");
  }
  {
    auto remainder = std::string_view{"1e400"};
    double d = -99.;
    check(!parse_next_token(remainder, d), "double overflow is rejected");
  }
  {
    auto remainder = std::string_view{"1e-400"};
    double d = -99.;
    check(parse_next_token(remainder, d) && d == 0., "underflow below the double range reads as zero");
  }
  {
    auto remainder = std::string_view{"1e39"};
    float f = -99.;
    check(!parse_next_token(remainder, f), "float overflow is rejected even when the value fits in a double");
  }
  {
    auto remainder = std::string_view{"1e-60"};
    float f = -99.;
    check(parse_next_token(remainder, f) && f == 0.F, "underflow below the float range reads as zero");
  }
}

// seed64() gives a distinct generator state to each of the consecutive packet seeds of a GPU build
void test_seed64_distinct_states() {
  std::println("seed64 of consecutive seeds...");
  constexpr std::uint64_t nseeds = 1U << 16U;
  constexpr std::uint64_t firstseed = 1ULL << 40U;  // a seed above the 32-bit range
  rngstate_type rngstate_low_seed{};
  rngstate_type rngstate_high_seed{};
  rngstate_low_seed.seed64(1);
  rngstate_high_seed.seed64(firstseed + 1);
  check(rngstate_low_seed != rngstate_high_seed, "seed64 distinguishes seeds that differ only in bit 40");

  std::vector<std::uint64_t> first_outputs;
  first_outputs.reserve(nseeds);
  for (std::uint64_t seed = firstseed; seed < firstseed + nseeds; seed++) {
    rngstate_type rngstate{};
    rngstate.seed64(seed);
    const auto out1 = static_cast<std::uint64_t>(rngstate());
    const auto out2 = static_cast<std::uint64_t>(rngstate());
    first_outputs.push_back((out1 << 32U) | out2);
  }
  std::ranges::sort(first_outputs);
  check(std::ranges::adjacent_find(first_outputs) == first_outputs.end(),
        "seed64 gives distinct states to consecutive seeds");
}

void test_ranks_have_distinct_rngstates() {
  std::println("generator states of the ranks...");
  constexpr std::int64_t seed_step = 13;
  // seeds that give rank_a and rank_b the same generator state, and no pair of lower ranks
  for (const auto& [seed, rank_a, rank_b] : {
           std::tuple{2084954900, 0, 1},
           std::tuple{26849009, 0, 52},
           std::tuple{26848879, 10, 62},
           std::tuple{6078592, 0, 125},
       }) {
    const rngstate_type rngstate_a{static_cast<std::uint32_t>(seed + (seed_step * rank_a))};
    const rngstate_type rngstate_b{static_cast<std::uint32_t>(seed + (seed_step * rank_b))};
    check(rngstate_a == rngstate_b,
          std::format("the seed {} gives ranks {} and {} the same generator state", seed, rank_a, rank_b));
    check(!ranks_have_distinct_rngstates(seed, seed_step, rank_b + 1),
          std::format("the seed {} gives two of {} ranks the same generator state", seed, rank_b + 1));
    check(ranks_have_distinct_rngstates(seed, seed_step, rank_b),
          std::format("the seed {} gives {} ranks different generator states", seed, rank_b));
  }
  check(ranks_have_distinct_rngstates(1281360349, seed_step, 1792),
        "the seed of the tests gives 1792 ranks different generator states");

  check(get_seed_with_distinct_rank_rngstates(1281360349, seed_step, 1792) == 1281360349,
        "the seed of the tests stays the same");
  check(get_seed_with_distinct_rank_rngstates(2084954900, seed_step, 2) == 2084954901,
        "the seed 2084954900 with 2 ranks changes to the next seed");
  // the next seed gives the last of the 61583 ranks a seed outside the 32-bit range
  check(!get_seed_with_distinct_rank_rngstates(4294166729, seed_step, 61583).has_value(),
        "the search tests no seed that gives a rank a seed outside the 32-bit range");
  check(get_seed_with_distinct_rank_rngstates(4294166730, seed_step, 61583) == 4294166730,
        "a seed that gives a rank a seed outside the 32-bit range comes back unchanged");
  // with a step of 1, the 14 rank seeds hold 2084954900 and 2084954913, and the search tests only one seed
  check(!get_seed_with_distinct_rank_rngstates(2084954900, 1, 14).has_value(),
        "the search gives no seed if each tested seed gives two ranks the same generator state");
}

void test_count_groundterm_levels() {
  std::println("ground term level count...");
  // The lowest levels of real ions, as (energies [eV], statistical weights). The static_asserts in input.h
  // show the LS coupling rules. These tests add ions with more levels.
  const auto count = [](const std::vector<double>& energies, const std::vector<float>& statweights) {
    return count_groundterm_levels(energies, statweights);
  };
  check(count({}, {}) == 0, "no levels");
  check(count({0., 0.1}, {2.F, 4.F}) == 2, "two-level 2P1/2,3/2 with no third level to compare with");
  check(count({0., 0.1}, {2.F, 2.F}) == 1, "two levels with the same statistical weight");

  // Fe I 5D4..0 (inverted) followed by 5F5 (g = 11)
  check(count({0., 0.0516, 0.0873, 0.1101, 0.1213, 0.8590, 0.9146}, {9.F, 7.F, 5.F, 3.F, 1.F, 11.F, 9.F}) == 5,
        "Fe I 5D4..0");
  // In this test the next two levels after Fe III 5D4..0 have statistical weights of 5 and 13.
  check(count({0., 0.0541, 0.0916, 0.1156, 0.1274, 2.4059, 2.4860}, {9.F, 7.F, 5.F, 3.F, 1.F, 5.F, 13.F}) == 5,
        "Fe III 5D4..0");
  // Co I 4F9/2..3/2 (inverted), then 3d8 4s2 4F9/2 (g = 10) only 0.2 eV above it
  check(count({0., 0.1012, 0.1744, 0.2243, 0.4318, 0.5136}, {10.F, 8.F, 6.F, 4.F, 10.F, 8.F}) == 4, "Co I 4F9/2..3/2");
  // Ti II 4F3/2..9/2 (normal) followed by b4F3/2 (g = 4)
  check(count({0., 0.0117, 0.0280, 0.0488, 0.1126, 0.1220}, {4.F, 6.F, 8.F, 10.F, 4.F, 6.F}) == 4, "Ti II 4F3/2..9/2");
  // Ni II 2D5/2,3/2 (inverted) followed by 4F9/2 (g = 10)
  check(count({0., 0.1868, 1.0407, 1.1568}, {6.F, 4.F, 10.F, 8.F}) == 2, "Ni II 2D5/2,3/2");
  // Sc II 3D1,2,3 (normal) followed by 1D2 (g = 5)
  check(count({0., 0.0084, 0.0220, 0.3150, 0.5955}, {3.F, 5.F, 7.F, 5.F, 5.F}) == 3, "Sc II 3D1,2,3");
  // Ca V 3P2,1,0 (inverted, splitting ratio 2.8) then 1D2
  check(count({0., 0.2981, 0.4061, 2.3347, 5.4350}, {5.F, 3.F, 1.F, 5.F, 1.F}) == 3, "Ca V 3P2,1,0");
  // Ar V 3P0,1,2 (normal) then 1D2
  check(count({0., 0.0948, 0.2517, 2.0209, 4.7007}, {1.F, 3.F, 5.F, 5.F, 1.F}) == 3, "Ar V 3P0,1,2");
  // Fe XI 3P2,1,0 (inverted). The splittings differ from the interval rule by a factor of 3.85. Then 1D2
  check(count({0., 1.5700, 1.7737, 4.6776, 10.0156}, {5.F, 3.F, 1.F, 5.F, 1.F}) == 3, "Fe XI 3P2,1,0");
  // Mg IV data gives 2P1/2 and 2P3/2 both at zero energy. The two levels stay in one term
  check(count({0., 0., 0.2762, 38.6251}, {2.F, 4.F, 2.F, 2.F}) == 2, "degenerate 2P1/2,3/2 pair");
}

void test_calculate_timesteps() {
  std::println("timestep grid calculation...");
  const double tmin = 2. * DAY;
  const double tmax = 50. * DAY;
  const int nts = 40;

  const auto check_grid = [=](const std::span<const globals::TimeStep> ts, const int ntimesteps,
                              const std::string_view grid_name, const auto& expected_time) {
    check(std::ssize(ts) == ntimesteps + 1, std::format("{} has the expected number of timesteps", grid_name));
    if (std::ssize(ts) != ntimesteps + 1) {
      return;
    }
    bool contiguous =
        ts.front().start == tmin && ts.back().start == tmax && ts.back().mid == tmax && ts.back().width == 0.;
    bool spacing_correct = true;
    for (int n = 0; n < ntimesteps; n++) {
      const auto& step = ts[n];
      const double next_start = ts[n + 1].start;
      const double expected_start = expected_time(n);
      const double expected_end = expected_time(n + 1.);
      contiguous = contiguous && step.width > 0. && step.mid > step.start && step.mid < step.start + step.width &&
                   std::abs(((step.start + step.width) / next_start) - 1.) < 1e-12;
      spacing_correct = spacing_correct && std::abs((step.width / (expected_end - expected_start)) - 1.) < 1e-12 &&
                        std::abs(((next_start / step.start) / (expected_end / expected_start)) - 1.) < 1e-12 &&
                        std::abs((step.mid / expected_time(n + 0.5)) - 1.) < 1e-12;
    }
    check(contiguous, std::format("{} covers the full time interval without gaps", grid_name));
    check(spacing_correct, std::format("{} has the expected widths, ratios and midpoints", grid_name));
  };

  check_grid(calculate_timesteps(TimeStepSizeMethod::LOGARITHMIC, tmin, tmax, nts, std::nullopt, std::nullopt), nts,
             "the logarithmic grid", [=](const double n) { return tmin * std::pow(tmax / tmin, n / nts); });
  check_grid(calculate_timesteps(TimeStepSizeMethod::CONSTANT, tmin, tmax, nts, std::nullopt, std::nullopt), nts,
             "the uniform grid", [=](const double n) { return tmin + (n * (tmax - tmin) / nts); });
  // The transition at 30 days leaves 20 logarithmic timesteps before the uniform part or 12 after it.
  constexpr double transition = 30. * DAY;
  check_grid(calculate_timesteps(TimeStepSizeMethod::LOGARITHMIC_THEN_CONSTANT, tmin, tmax, nts, 1., 30.), nts,
             "the grid with a uniform end", [=](const double n) {
               return n < 20. ? tmin * std::pow(transition / tmin, n / 20.) : transition + ((n - 20.) * DAY);
             });
  check_grid(calculate_timesteps(TimeStepSizeMethod::CONSTANT_THEN_LOGARITHMIC, tmin, tmax, nts, 1., 30.), nts,
             "the grid with a uniform start", [=](const double n) {
               return n < 28. ? tmin + (n * DAY) : transition * std::pow(tmax / transition, (n - 28.) / 12.);
             });
  check_grid(calculate_timesteps(TimeStepSizeMethod::LOGARITHMIC, tmin, tmax, 1, std::nullopt, std::nullopt), 1,
             "the single logarithmic timestep", [=](const double n) { return tmin * std::pow(tmax / tmin, n); });
}

void test_rank_outfile_name() {
  std::println("per-rank output filename matching...");
  bool match_all = true;
  for (const auto* const name : {
           "output_0-0.txt",
           "output_123-45.txt",
           "estimators_0000.out",
           "nlte_0003.out",
           "radfield_0100.out",
           "macroatom_0000.out",
           "output_0-0.txt.zst",
           "estimators_0000.out.gz",
           "radfield_0000.out.xz",
       }) {
    match_all = match_all && is_rank_outfile_name(name);
  }
  check(match_all, "generated per-rank filenames are matched, with and without compression extensions");

  bool match_none = false;
  for (const auto* const name : {
           "output_0.txt",
           "output_a-0.txt",
           "output_-0.txt",
           "output_0-.txt",
           "output_0-0.log",
           "estimators_00x0.out",
           "estimators_.out",
           "estimators_0000.dat",
           "nlte_0000.OUT",
           "spec.out",
           "packets00_0000.out",
           "deposition.out",
           "model.txt",
           "input.txt",
           "output_0-0.txt.bz2",
           "estimators_0000.out.zst.zst",
       }) {
    match_none = match_none || is_rank_outfile_name(name);
  }
  check(!match_none, "other filenames are never matched, so they cannot be deleted from a job folder");
}

void test_allranks_outfile_or_cache_name() {
  std::println("names of the combined output files and of the estimator caches...");
  bool match_all = true;
  for (const auto* const name : {
           "estimators_allranks.out",
           "estimators_allranks.out.zst",
           "estimators_allranks.out.gz",
           "estimators_allranks.out.xz",
           "estimators_allranks.out.parquet",
           "nlte_allranks.out.zst",
           "radfield_allranks.out",
           "macroatom_allranks.out.zst",
           "estimbatch00_0000_0099.out.parquet.tmp",
           "estimbatch01_0100_0199.out.parquet",
       }) {
    match_all = match_all && is_allranks_outfile_or_cache_name(name);
  }
  check(match_all, "the function matches the combined output files and the estimator caches of artistools");

  bool match_none = false;
  for (const auto* const name : {
           "estimators_allranks.out.bak",
           "estimators_allranks.out.zst.zst",
           "estimators_allranks.txt",
           "nlte_allranks.out.bak",
           "deposition_allranks.out",
           "estimators_allranks_0000.out",
           "estimators_selection.parquet",
           "estimators_0000.out",
           "estimators_0000.out.parquet",
           "estimbatch_notes.parquet",
           "estimbatch00_0000.out.parquet.tmp",
           "estimbatch00_0000_0099.out.parquet.bak",
           "estimbatch00_00x0_0099.out.parquet.tmp",
           ".estimators_allranks.out.parquet.replace-lock",
       }) {
    match_none = match_none || is_allranks_outfile_or_cache_name(name);
  }
  check(!match_none, "the function matches none of the other filenames");
}

void test_anderson_accelerator() {
  std::println("Anderson accelerator...");
  // linear map with the contraction factors 0.9 and -0.7, fixed point (10, 2)
  const auto linear_map = [](const std::array<double, 2>& x) {
    return std::array<double, 2>{(0.9 * x[0]) + 1.0, (-0.7 * x[1]) + 3.4};
  };
  // iterate the map from x until g is within 1e-8 of the fixed point, and return the count and the iterate
  const auto iterate = [](const std::size_t depth, const auto& map, std::array<double, 2> x,
                          const std::array<double, 2>& fixedpoint) {
    AndersonAccelerator<2> acc(depth, 2);
    int iterations = 0;
    constexpr int max_iterations = 1000;
    for (; iterations < max_iterations; iterations++) {
      const auto g = map(x);
      if (std::abs(g[0] - fixedpoint[0]) < 1e-8 && std::abs(g[1] - fixedpoint[1]) < 1e-8) {
        break;
      }
      x = acc.next(x, g);
    }
    check(iterations < max_iterations, std::format("the iteration at depth {} converges before the limit", depth));
    return std::pair{iterations, x};
  };
  const std::array<double, 2> x0{0., 0.};
  const std::array<double, 2> linear_fixedpoint{10., 2.};
  const auto [iterations_plain, x_plain] = iterate(0, linear_map, x0, linear_fixedpoint);
  const auto [iterations_depth1, x_depth1] = iterate(1, linear_map, x0, linear_fixedpoint);
  const auto [iterations_depth2, x_depth2] = iterate(2, linear_map, x0, linear_fixedpoint);
  const auto [iterations_depth4, x_depth4] = iterate(4, linear_map, x0, linear_fixedpoint);
  check(iterations_plain > 100, "plain successive substitution needs more than 100 iterations");
  check(iterations_depth1 < iterations_plain / 4, "Anderson depth 1 needs fewer than a quarter of the iterations");
  check(iterations_depth2 <= 4, "Anderson depth 2 solves a linear 2-D map in at most 4 iterations");
  check(std::abs(x_depth2[0] - 10.) < 1e-6 && std::abs(x_depth2[1] - 2.) < 1e-6,
        "Anderson depth 2 reaches the fixed point");
  // the accelerator limits a depth above the state dimension to the state dimension
  check(iterations_depth4 == iterations_depth2 && x_depth4 == x_depth2,
        "Anderson depth 4 on a 2-D map is the same as depth 2");

  const auto cycle_map = [](const std::array<double, 2>& x) { return std::array<double, 2>{6. - x[0], 2. - x[1]}; };
  const std::array<double, 2> cycle_start{0., 10.};
  const auto cycle_end = cycle_map(cycle_start);
  const auto [iterations_cycle, x_cycle] = iterate(2, cycle_map, cycle_start, {3., 1.});
  check(iterations_cycle < 10, "Anderson acceleration solves a cycle of length two");

  // Supply three states of the cycle. The two residual differences have opposite signs and equal magnitudes.
  AndersonAccelerator<2> cycle_acc(2, 2);
  check(cycle_acc.next(cycle_start, cycle_end) == cycle_end, "the first step follows the cycle");
  const auto midpoint = cycle_acc.next(cycle_end, cycle_start);
  const auto midpoint_after_fallback = cycle_acc.next(cycle_start, cycle_end);
  for (const auto& result : {midpoint, midpoint_after_fallback}) {
    check_close(result[0], 3., 1e-12, "the step at depth one gives the first coordinate of the midpoint");
    check_close(result[1], 1., 1e-12, "the step at depth one gives the second coordinate of the midpoint");
  }

  AndersonAccelerator<2> acc(2, 2);
  const std::array<double, 2> xa{1., 1.};
  const auto ga = linear_map(xa);
  check(acc.next(xa, ga) == ga, "the first Anderson step returns the map output");
  const std::array<double, 2> x1{2., 3.};
  const auto g1 = linear_map(x1);
  check(acc.next(x1, g1) != g1, "the second Anderson step changes the iterate");
  auto acc_with_history = acc;
  acc.reset();
  check(acc_with_history.next(xa, ga) != ga, "the history changes the next Anderson step");
  check(acc.next(xa, ga) == ga, "after a reset the Anderson step returns the map output");

  // a state of a dimension that the caller knows only at run time: the accelerator uses the leading
  // entries and passes the other entries through, so a map of two active entries in a state of four
  // gives the same iterates as the state of two. The constructor limits the requested depth 4 to the dimension 2
  AndersonAccelerator<4> acc_dyn(4, 2);
  check(acc_dyn.get_dimension() == 2, "the accelerator keeps the dimension of the constructor");
  std::array<double, 4> x_dyn{};
  AndersonAccelerator<2> acc_ref(2, 2);
  std::array<double, 2> x_ref{0., 0.};
  // The two accelerators do the same arithmetic on the leading entries, but the sums run over arrays
  // of a different size. A build with fast math can group the two sizes differently, and the
  // least-squares solve near the fixed point makes such a difference larger. Compare these entries
  // with a tolerance. The entries above the dimension are copies, so they must agree exactly.
  const auto close = [](const double a, const double b) { return std::abs(a - b) <= 1e-9 * std::max(1., std::abs(b)); };
  bool embedded_matches = true;
  for (int i = 0; i < 6; i++) {
    const auto g_ref = linear_map(x_ref);
    const std::array g_dyn{g_ref[0], g_ref[1], 7. + i, -3. - i};
    x_ref = acc_ref.next(x_ref, g_ref);
    x_dyn = acc_dyn.next(x_dyn, g_dyn);
    embedded_matches = embedded_matches && close(x_dyn[0], x_ref[0]) && close(x_dyn[1], x_ref[1]) &&
                       x_dyn[2] == g_dyn[2] && x_dyn[3] == g_dyn[3];
  }
  check(embedded_matches, "a map of two active entries in a state of four gives the iterates of a state of two");
  check(std::abs(x_dyn[0] - 10.) < 1e-6 && std::abs(x_dyn[1] - 2.) < 1e-6,
        "the accelerator of a run-time dimension reaches the fixed point");

  acc_dyn.reset(4);
  check(acc_dyn.get_dimension() == 4, "a reset with a dimension changes the dimension");
  const std::array<double, 4> x4{1., 2., 3., 4.};
  const std::array<double, 4> g4{1.5, 2.5, 3.5, 4.5};
  check(acc_dyn.next(x4, g4) == g4, "after a reset with a new dimension the step returns the map output");
}

void test_gth_solver() {
  std::println("GTH stationary distribution solver...");

  // build matrices in the NLTE solver layout A[(to * n) + from]: each off-diagonal holds a transition rate and each
  // diagonal element holds the negated column sum, as the NLTE rate matrix assembly does (GTH must never read it)
  const auto set_rate = [](std::vector<double>& matrix, const ptrdiff_t n, const ptrdiff_t from, const ptrdiff_t to,
                           const double rate) {
    matrix[(to * n) + from] += rate;
    matrix[(from * n) + from] -= rate;
  };

  // three-state chain with the exact stationary distribution {53, 23, 18} / 94 from the Markov chain tree theorem
  // (each state's weight is the sum over its rooted spanning trees of the product of the tree's rates)
  const auto make_threestate_matrix = [&set_rate] {
    std::vector<double> matrix(3 * 3, 0.);
    set_rate(matrix, 3, 0, 1, 1.);
    set_rate(matrix, 3, 0, 2, 2.);
    set_rate(matrix, 3, 1, 0, 3.);
    set_rate(matrix, 3, 1, 2, 4.);
    set_rate(matrix, 3, 2, 0, 5.);
    set_rate(matrix, 3, 2, 1, 6.);
    return matrix;
  };

  const auto check_threestate_result = [](const std::vector<double>& vec_x, const std::string_view description) {
    constexpr std::array expected{53. / 94., 23. / 94., 18. / 94.};
    for (ptrdiff_t k = 0; k < std::ssize(expected); k++) {
      check_close(vec_x[k], expected[k], 1e-14, description);
    }
  };

  // A birth-death chain of adjacent states. rate_up[k] is the rate from state k to k + 1, and rate_down[k]
  // is the rate in the opposite direction. The function fills the matrix of the caller and does not return
  // one, because gcc 16.0.1 with LTO gives an incorrect maybe-uninitialized warning for a returned vector
  // with a size that depends on the data. Test the return by value again after a change of gcc.
  const auto make_chain_matrix = [&set_rate](std::vector<double>& matrix, const std::span<const double> rate_up,
                                             const std::span<const double> rate_down) {
    const auto n = std::ssize(rate_up) + 1;
    matrix.assign(n * n, 0.);
    for (ptrdiff_t k = 0; k < n - 1; k++) {
      set_rate(matrix, n, k, k + 1, rate_up[k]);
      set_rate(matrix, n, k + 1, k, rate_down[k]);
    }
  };

  {
    auto matrix = make_threestate_matrix();
    std::vector<double> vec_x(3, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH solves an irreducible three-state chain");
    check_threestate_result(vec_x, "GTH three-state stationary distribution");
  }

  {
    // corrupting the diagonal cannot change the result because GTH never reads it
    auto matrix = make_threestate_matrix();
    matrix[(0 * 3) + 0] = 12345.;
    matrix[(1 * 3) + 1] = -67890.;
    matrix[(2 * 3) + 2] = 0.5;
    std::vector<double> vec_x(3, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH solves with a corrupted diagonal");
    check_threestate_result(vec_x, "GTH ignores the diagonal");
  }

  {
    // birth-death chain with extreme dynamic range: GTH must reproduce the exact detailed-balance ratios of
    // neighbouring populations (the componentwise relative accuracy that motivates the algorithm, where an LU solve
    // with a normalisation row loses the small components to absolute rounding)
    constexpr std::array<double, 3> rate_up = {2e10, 3e-4, 5e2};
    constexpr std::array<double, 3> rate_down = {7e-6, 1e8, 4e-1};
    std::vector<double> matrix;
    make_chain_matrix(matrix, rate_up, rate_down);
    std::vector<double> vec_x(rate_up.size() + 1, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH solves a birth-death chain");
    for (ptrdiff_t k = 0; k < std::ssize(rate_up); k++) {
      check_close(vec_x[k + 1] / vec_x[k], rate_up[k] / rate_down[k], 1e-13,
                  "GTH birth-death chain preserves a detailed-balance population ratio");
    }
  }

  {
    // seven-state chain whose raw stationary weights span 1e360 relative to state zero, which would overflow the
    // double range without the subtraction-free rescaling in the back-substitution
    const std::vector<double> rate_up(6, 1e30);
    const std::vector<double> rate_down(6, 1e-30);
    std::vector<double> matrix;
    make_chain_matrix(matrix, rate_up, rate_down);
    std::vector<double> vec_x(7, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH survives raw weights beyond the double range");
    check(std::ranges::all_of(vec_x, [](const double x) { return std::isfinite(x) && x >= 0.; }),
          "GTH extreme-ratio distribution is finite and non-negative");
    check_close(vec_x[6], 1., 1e-12, "GTH extreme-ratio distribution is dominated by the top state");
    check_close(vec_x[5] / vec_x[6], 1e-60, 1e-12, "GTH extreme-ratio detailed-balance ratio survives the rescaling");
  }

  {
    // a single up/down rate ratio of 1e400 exceeds the double range outright: the pre-division rescaling must keep
    // the dominant state finite instead of letting the weight overflow to infinity and decay into NaNs
    std::vector<double> matrix;
    make_chain_matrix(matrix, std::array{1e200}, std::array{1e-200});
    std::vector<double> vec_x(2, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH solves a two-state chain with a weight ratio beyond the double range");
    check(std::ranges::all_of(vec_x, [](const double x) { return std::isfinite(x) && x >= 0.; }),
          "GTH beyond-range-ratio distribution is finite and non-negative");
    check_close(vec_x[1], 1., 1e-12, "GTH beyond-range-ratio distribution is dominated by the top state");
  }

  {
    // state 2 has no departure rate: the chain is reducible, so the solve must fail, identify state 2, and leave the
    // output vector untouched
    std::vector<double> matrix(3 * 3, 0.);
    set_rate(matrix, 3, 0, 1, 1.);
    set_rate(matrix, 3, 1, 0, 2.);
    set_rate(matrix, 3, 1, 2, 3.);
    std::vector<double> vec_x(3, -42.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(result.has_value() && result.value() == 2, "GTH reports a state with no departure rate");
    check(std::ranges::all_of(vec_x, [](const double x) { return x == -42.; }),
          "GTH leaves the output vector untouched on failure");
  }

  {
    // two decoupled two-state blocks: eliminating state 3 succeeds (it connects to state 2), then state 2 has no
    // rate into states 0 or 1 and the solve must fail there
    std::vector<double> matrix(4 * 4, 0.);
    set_rate(matrix, 4, 0, 1, 1.);
    set_rate(matrix, 4, 1, 0, 2.);
    set_rate(matrix, 4, 2, 3, 3.);
    set_rate(matrix, 4, 3, 2, 4.);
    std::vector<double> vec_x(4, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(result.has_value() && result.value() == 2, "GTH detects decoupled blocks of states");
  }

  {
    // The ratio of the rates between states 0 and 1 forces the solver to reduce the weight of state 0 to zero.
    // A further scale change cannot remove the non-finite product of that weight and the infinite rate.
    // The solver removes state 2 first. The rate from 0 to 2 stays infinite for the back substitution.
    std::vector<double> matrix(3 * 3, 0.);
    set_rate(matrix, 3, 0, 1, 1e200);
    set_rate(matrix, 3, 1, 0, 1e-200);
    set_rate(matrix, 3, 2, 0, 1.);
    set_rate(matrix, 3, 0, 2, std::numeric_limits<double>::infinity());
    std::vector<double> vec_x(3, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH terminates on an unrescuable non-finite inflow");
    check(!std::isfinite(vec_x[2]), "GTH passes the unrescuable inflow through as a non-finite population");
  }

  {
    // a single state has stationary distribution {1}, and the value in the (never-read) diagonal is irrelevant
    std::vector<double> matrix{12345.};
    std::vector<double> vec_x(1, 0.);
    const auto result = gth_stationary_distribution(matrix, vec_x);
    check(!result.has_value(), "GTH solves the single-state chain");
    check_close(vec_x[0], 1., 1e-15, "GTH single-state distribution is {1}");
  }
}

void test_ionfractions_from_pop_ratios() {
  std::println("Ion fractions from population ratios...");
  std::array<double, 3> ionfractions{};
  calculate_ionfractions_from_pop_ratios(std::array{6., 0.5}, ionfractions);
  check_close(ionfractions[0], 3. / 4.5, 1e-14, "the ion fraction of the lowest ion from the population ratios");
  check_close(ionfractions[1], 0.5 / 4.5, 1e-14, "the ion fraction of the middle ion from the population ratios");
  check_close(ionfractions[2], 1. / 4.5, 1e-14, "the ion fraction of the uppermost ion from the population ratios");

  // the product of the ratios is 2.5e399, which is larger than the maximum of a double
  std::array<double, 4> ionfractions_of_overflowing_product{};
  calculate_ionfractions_from_pop_ratios(std::array{0.25, 1e200, 1e200}, ionfractions_of_overflowing_product);
  check_close(ionfractions_of_overflowing_product[0], 0.2, 1e-12,
              "the ion fraction of the lowest ion after an overflow");
  check_close(ionfractions_of_overflowing_product[1], 0.8, 1e-12,
              "the ion fraction of the dominant ion after an overflow");
  check_close(ionfractions_of_overflowing_product[2], 0.8e-200, 1e-12,
              "the ion fraction of a trace ion after an overflow");
  check(ionfractions_of_overflowing_product[3] == 0., "an ion fraction below the range of a double is zero");

  calculate_ionfractions_from_pop_ratios(std::array{std::numeric_limits<double>::infinity(), 2.}, ionfractions);
  check_close(ionfractions[0], 1., 1e-14, "an infinite population ratio puts the element into the lower ion");
  check(ionfractions[1] >= 0. && ionfractions[1] < 1e-300 && ionfractions[2] >= 0. && ionfractions[2] < 1e-300,
        "an infinite population ratio leaves almost no population in the upper ions");
}

void test_nonthermal_solve_upper_triangular() {
  std::println("Spencer-Fano compacted upper triangular solver...");
  constexpr int sfpts = nonthermal::SFPTS;

  // deterministic 64-bit LCG (Knuth MMIX constants) giving uniform doubles in [0, 1)
  uint64_t lcgstate = 20260808;
  const auto next_uniform = [&lcgstate] {
    lcgstate = (lcgstate * 6364136223846793005ULL) + 1442695040888963407ULL;
    return std::ldexp(static_cast<double>(lcgstate >> 11U), -53);
  };

  // element (i, j) of the compacted upper triangular matrix (same layout as nonthermal.cc's uppertriangular())
  const auto uppertriangular = [](const int i, const int j) { return (sfpts * i) - (i * (i + 1) / 2) + j; };

  // diagonally dominant upper triangular system: diagonal in [1, 2), off-diagonal magnitude < 2^-13
  std::vector<double> uppertri(static_cast<size_t>(sfpts) * (sfpts + 1) / 2);
  for (int i = 0; i < sfpts; i++) {
    uppertri[uppertriangular(i, i)] = 1. + next_uniform();
    for (int j = i + 1; j < sfpts; j++) {
      uppertri[uppertriangular(i, j)] = std::ldexp(next_uniform() - 0.5, -12);
    }
  }
  std::array<double, sfpts> bvec{};
  for (auto& b : bvec) {
    b = 2. * (next_uniform() - 0.5);
  }
  // exact zeros in the last rows (solved first) exercise the skip-division-on-exact-zero path. A division
  // of zero by the negative diagonal would give -0.
  for (int i = sfpts - 8; i < sfpts; i++) {
    bvec[i] = 0.;
    uppertri[uppertriangular(i, i)] *= -1.;
  }

  std::array<double, sfpts> xvec{};
  nonthermal::solve_upper_triangular(uppertri, bvec, xvec);

  // back substitution on this diagonally dominant system is accurate to a small multiple of machine epsilon
  bool residuals_are_small = true;
  for (int i = 0; i < sfpts; i++) {
    double matvecprod = 0.;
    for (int j = i; j < sfpts; j++) {
      matvecprod += uppertri[uppertriangular(i, j)] * xvec[j];
    }
    const double residual = bvec[i] - matvecprod;
    residuals_are_small =
        residuals_are_small && std::isfinite(xvec[i]) && std::isfinite(residual) && std::abs(residual) < 1e-11;
  }
  check(residuals_are_small, "each solution entry is finite and each residual is below 1e-11 in magnitude");
  check(std::ranges::all_of(std::span(xvec).last(8),
                            [](const double x) { return std::bit_cast<uint64_t>(x) == std::bit_cast<uint64_t>(0.); }),
        "exactly-zero rhs rows give exactly +0. solution values");
}

void test_chargetransfer_helpers() {
  std::println("charge transfer rate fit and helpers...");
  // fit form of Kingdon & Ferland (1996), ApJS, 106, 205-211, doi:10.1086/192335:
  // k = a * (T/1e4)^b * (1 + c * exp(d * T/1e4)) * exp(-eexp/T)
  check(chargetransfer::evaluate_ctfit(1e-9, 0., 0., 0., 0., 1e3, 1e5, 1e4) == 1e-9,
        "evaluate_ctfit gives the coefficient a at T = 1e4 K for a flat fit");
  check_close(chargetransfer::evaluate_ctfit(1e-9, 1., 0., 0., 0., 1e3, 1e5, 2e4), 2e-9, 1e-12,
              "evaluate_ctfit applies the power law term");
  check_close(chargetransfer::evaluate_ctfit(1e-9, 1., 0., 0., 0., 1e3, 1e5, 1e7), 10e-9, 1e-12,
              "evaluate_ctfit clamps the fit temperature at tmax");
  check_close(chargetransfer::evaluate_ctfit(1e-9, 0., 1., -1., 0., 1e3, 1e5, 1e4), 1e-9 * (1. + std::exp(-1.)), 1e-12,
              "evaluate_ctfit applies the exponential correction term");
  check_close(chargetransfer::evaluate_ctfit(1e-9, 0., 0., 0., 2e4, 1e3, 1e5, 1e4), 1e-9 * std::exp(-2.), 1e-12,
              "evaluate_ctfit applies the Boltzmann factor of an endothermic fit");
  check(chargetransfer::evaluate_ctfit(1e-9, 0., -2., 0., 0., 1e3, 1e5, 1e4) == 0.,
        "evaluate_ctfit floors a negative fit value at zero");

  // Landau-Zener cross section for capture by a doubly charged ion from a neutral donor
  const double deltae = 2. * EV;
  const double ip_donor = 13. * EV;
  const double sigma_mid = chargetransfer::sigma_lz_channel(2, deltae, ip_donor, 1e7);
  check(sigma_mid > 0., "sigma_lz_channel is positive for a favourable energy defect");

  // the cross section stays below the geometric limit pi * rx^2 (the transfer probability tops out at 0.5)
  const double rx_cm = A_BOHR_CM * E_HARTREE / deltae;
  check(sigma_mid < PI * rx_cm * rx_cm, "sigma_lz_channel stays below the geometric limit");

  // the crossing is traversed adiabatically at a very low velocity and diabatically at a high
  // velocity, so the cross section vanishes at both ends
  check(chargetransfer::sigma_lz_channel(2, deltae, ip_donor, 1e2) < 1e-3 * sigma_mid,
        "sigma_lz_channel vanishes in the adiabatic low velocity limit");
  check(chargetransfer::sigma_lz_channel(2, deltae, ip_donor, 5e8) < sigma_mid,
        "sigma_lz_channel decreases in the diabatic high velocity limit");

  // a large energy defect moves the crossing inward and suppresses the rate
  check(chargetransfer::sigma_lz_channel(2, 15. * EV, ip_donor, 1e7) < sigma_mid,
        "sigma_lz_channel is smaller for a large energy defect");

  // in the weak coupling limit, the cross section of a channel is 4 pi w rx^2 / v, and the channels add
  const auto sigma_weak_coupling_charge2 = [ip_donor](const double deltae_erg, const double v_cms) {
    const double rx_au = E_HARTREE / deltae_erg;
    const double du_au = rx_au * rx_au * std::exp(-std::sqrt(2. * ip_donor / E_HARTREE) * rx_au);
    const double w_au = PI / 2. * du_au * du_au * rx_au * rx_au;
    return 4. * PI * w_au * rx_au * rx_au * A_BOHR_CM * A_BOHR_CM * V_ATOMIC_CMS / v_cms;
  };
  check_close(chargetransfer::sigma_lz_channel(2, deltae, ip_donor, 1e9), sigma_weak_coupling_charge2(deltae, 1e9),
              2e-3, "sigma_lz_channel gives the weak coupling limit of one channel");
  const auto deltae_weak = std::array{2. * EV, 2.1 * EV, 2.2 * EV};
  check_close(chargetransfer::sigma_lz_channels(2, deltae_weak, ip_donor, 1e9),
              sigma_weak_coupling_charge2(deltae_weak[0], 1e9) + sigma_weak_coupling_charge2(deltae_weak[1], 1e9) +
                  sigma_weak_coupling_charge2(deltae_weak[2], 1e9),
              2e-3, "sigma_lz_channels gives the sum of the weak coupling limits of the channels");
  const auto deltae_equal = std::array{deltae, deltae};
  check_close(chargetransfer::sigma_lz_channels(2, deltae_equal, ip_donor, 1e9),
              2. * sigma_weak_coupling_charge2(deltae, 1e9), 2e-3,
              "sigma_lz_channels gives the sum of the weak coupling limits of two channels with equal energies");

  // the converged values of the impact parameter integral, from Gauss-Legendre quadrature over the incidence angle on
  // each segment, with no early stop of the inbound walk
  check_close(chargetransfer::sigma_lz_channel(2, deltae, ip_donor, 1e7), 3.959259e-17, 1e-2,
              "sigma_lz_channel agrees with the converged integral of one channel");
  check_close(chargetransfer::sigma_lz_channel(2, deltae, 6. * EV, 1.5e6), 3.041778e-24, 1e-2,
              "sigma_lz_channel agrees with the converged integral of one adiabatic channel");

  // many capture channels: the sequential crossings keep the total transfer probability below one,
  // so the cross section stays below the geometric limit of the outermost crossing, and the set
  // transfers at least as much as its outermost channel alone
  constexpr int ndeltae = 200;
  std::vector<double> deltae_list(ndeltae);
  for (int i = 0; i < ndeltae; i++) {
    deltae_list[i] = (1. + (0.01 * i)) * EV;
  }
  const double ip_donor_heavy = 6. * EV;
  const double sigma_many = chargetransfer::sigma_lz_channels(2, deltae_list, ip_donor_heavy, 3e5);
  const double rx_outer_cm = A_BOHR_CM * E_HARTREE / (1. * EV);
  check(sigma_many > 0., "sigma_lz_channels is positive for a dense set of channels");
  check(sigma_many <= PI * rx_outer_cm * rx_outer_cm,
        "sigma_lz_channels stays below the geometric limit of the outermost crossing");
  check(sigma_many >= 0.99 * chargetransfer::sigma_lz_channel(2, 1. * EV, ip_donor_heavy, 3e5),
        "sigma_lz_channels transfers at least as much as the outermost channel alone");
  check_close(sigma_many, 4.375692e-14, 1e-2,
              "sigma_lz_channels agrees with the converged integral of a dense set of channels");

  // the flat estimate for a singly charged ion: the tabulated median up to 4 eV, then the floor
  check(chargetransfer::singly_charged_ratecoeff(2. * EV) == 1e-12,
        "singly_charged_ratecoeff gives the flat rate for a small energy release");
  check(chargetransfer::singly_charged_ratecoeff(4. * EV) == 1e-12,
        "singly_charged_ratecoeff gives the flat rate at the 4 eV edge");
  check(chargetransfer::singly_charged_ratecoeff(5. * EV) == 1e-14,
        "singly_charged_ratecoeff gives the radiative floor for a large energy release");
  check(chargetransfer::singly_charged_ratecoeff(0.) == 0.,
        "singly_charged_ratecoeff gives zero for a reaction with no energy release");
  check(chargetransfer::singly_charged_ratecoeff(-1. * EV) == 0.,
        "singly_charged_ratecoeff gives zero for an endothermic reaction");
}

// the composite Simpson rule of the rate coefficient integrals
void test_simpson_integrator() {
  std::println("Simpson integrator...");
  check_close(simpson_integrator([](const double x) { return std::sin(x); }, 0., std::numbers::pi, 1001), 2., 5e-11,
              "simpson_integrator of sin over [0, pi] is 2");

#ifndef USE_SIMPSON_INTEGRATOR
  // The reference is the sum of one Gauss-Kronrod quadrature for each table interval, which a GPU build does not have.
  // The function has a change of gradient at each inner table point, as a cross-section table with linear
  // interpolation gives. The table points are at multiples of 0.01.
  const auto zigzag_times_exp = [](const double x) {
    const double table_position = x * 100.;
    const int interval = static_cast<int>(table_position);
    const double fraction = table_position - interval;
    const double table_value = (interval % 2 == 0) ? 1. + (2. * fraction) : 3. - (2. * fraction);
    return table_value * std::exp(-3. * x);
  };
  double abserr{NAN};
  double integral_each_interval = 0.;
  for (int interval = 0; interval < 90; interval++) {
    integral_each_interval += integrator<31>(zigzag_times_exp, interval / 100., (interval + 1) / 100., 1e-10, &abserr);
  }
  const double integral_simpson = simpson_integrator(zigzag_times_exp, 0., 0.9, 181);
  check_close(integral_simpson, integral_each_interval, 1e-9,
              "simpson_integrator with a sample at each table point and at the middle of each table interval resolves "
              "a table with linear interpolation");

  if constexpr (RATECOEFF_INTEGRALS_USE_SIMPSON_RULE) {
    // the table layout of a phixsdata.txt file without phixsdata_v2.txt, which has 90 table intervals below the upper
    // limit of the integrals
    set_photoionisation_table_grid(100, 0.1, false);
    check_close(ratecoeff_integrator(zigzag_times_exp, 0., 0.9, 1e-10), integral_simpson, 1e-12,
                "ratecoeff_integrator has a sample at each table point and at the middle of each table interval");
  }
#endif
}

// the TOMS 748 root finder and Gauss-Kronrod quadrature extracted from Boost.Math
void test_toms748_and_gauss_kronrod() {
  std::println("TOMS 748 root finder and Gauss-Kronrod quadrature...");
  const auto f_cosfixedpoint = [](const double x) { return std::cos(x) - x; };
  std::uintmax_t iterations = 50;
  const auto [rootlow, roothigh] =
      toms748_solve(f_cosfixedpoint, 0., 1., f_cosfixedpoint(0.), f_cosfixedpoint(1.), ftol<1e-12>, iterations);
  const double root = 0.5 * (rootlow + roothigh);
  check(std::fabs(root - 0.7390851332151607) < 1e-10, "toms748_solve finds the fixed point of cos(x)");
  check(iterations < 50, "toms748_solve converges in fewer than the maximum iterations");

#ifndef USE_SIMPSON_INTEGRATOR
  // in a GPU build, integrator() is the Simpson rule, which gives no error estimate
  double abserr{NAN};
  const double integral_sin =
      integrator([](const double x) { return std::sin(x); }, 0., std::numbers::pi, 1e-10, &abserr);
  check(std::fabs(integral_sin - 2.) < 1e-12, "gauss_kronrod_integrate of sin over [0, pi] is 2");
  check(abserr < 1e-10, "gauss_kronrod_integrate error estimate is small for a smooth integrand");

  // sqrt(pi / 100) / 2 * (erf(117) + erf(3))
  const double integral_bump =
      integrator<31>([](const double x) { return std::exp(-100. * (x - 0.3) * (x - 0.3)); }, 0., 12., 1e-10, &abserr);
  check(std::fabs(integral_bump - 0.17724342737116647) < 1e-9,
        "31-point adaptive gauss_kronrod_integrate resolves a narrow Gaussian bump");
#endif
}

// a new folder below the temporary folder, which is the working folder while the object exists
class TemporaryWorkingFolder {
 public:
  explicit TemporaryWorkingFolder(const std::string_view test_name)
      : folder(std::filesystem::temp_directory_path() / std::format("artis_unittests_{}_{}", test_name, getpid())),
        previous_working_folder(std::filesystem::current_path()) {
    if (!std::filesystem::create_directory(folder)) {
      fatal_crash("The folder '{}' exists already. Remove it if no other run of the unit tests uses it.",
                  folder.string());
    }
    std::filesystem::current_path(folder);
  }

  TemporaryWorkingFolder(const TemporaryWorkingFolder&) = delete;
  auto operator=(const TemporaryWorkingFolder&) -> TemporaryWorkingFolder& = delete;
  TemporaryWorkingFolder(TemporaryWorkingFolder&&) = delete;
  auto operator=(TemporaryWorkingFolder&&) -> TemporaryWorkingFolder& = delete;

  ~TemporaryWorkingFolder() {
    std::error_code ec;
    std::filesystem::current_path(previous_working_folder, ec);
    check(!ec, "the unit tests go back to the working folder");
    std::filesystem::remove_all(folder, ec);
    check(!ec, "the unit tests remove the temporary folder");
  }

 private:
  std::filesystem::path folder;
  std::filesystem::path previous_working_folder;
};

#ifdef USE_ZSTD

auto read_all_text(const std::string_view filename) -> std::string {
  auto infile = istream_required(filename);
  return {std::istreambuf_iterator<char>(infile), std::istreambuf_iterator<char>()};
}

// istream_required() opens the compressed file when the plain file is absent. The test writes the
// file in two zstd frames, so the stream must continue over a frame boundary. The text is larger
// than the decompression buffer.
void test_zstd_input_stream() {
  std::println("zstd compressed input file...");
  std::string text;
  for (int linenum = 0; linenum < 60000; linenum++) {
    text += std::format("line {} value {:.6e}\n", linenum, linenum * 0.5);
  }
  const auto textview = std::string_view(text);
  const auto half = text.size() / 2;

  std::string compressed;
  for (const auto part : {textview.substr(0, half), textview.substr(half)}) {
    std::string frame(ZSTD_compressBound(part.size()), '\0');
    const size_t framesize = ZSTD_compress(frame.data(), frame.size(), part.data(), part.size(), 3);
    if (ZSTD_isError(framesize) != 0U) {
      check(false, std::format("zstd compression failed with {}", ZSTD_getErrorName(framesize)));
      return;
    }
    compressed.append(frame, 0, framesize);
  }

  const std::string filename = "unittests_zstd_input.txt";
  const auto zstfilename = filename + ".zst";
  {
    auto outfile = std::ofstream(zstfilename, std::ios::binary);
    outfile.write(compressed.data(), std::ssize(compressed));
    outfile.close();
    if (outfile.fail()) {
      check(false, "the test writes and closes the compressed input file");
      return;
    }
  }

  auto infile = istream_required(filename);
  std::string line;
  check(static_cast<bool>(std::getline(infile, line)) && line == "line 0 value 0.000000e+00",
        "istream_required reads the first line of the compressed file");

  check(read_all_text(filename) == text, "the decompressed text matches the input text");

  check(inputfile_exists(filename), "inputfile_exists finds the compressed file");
  std::filesystem::remove(zstfilename);
  check(!inputfile_exists(filename), "inputfile_exists gives false after the removal");
}

// open_output_file() writes a zstd file, and each flush ends a frame, as the estimator files do. The
// file must read back as the same text.
void test_zstd_output_stream() {
  std::println("zstd compressed output file...");
  const std::string filename = "unittests_zstd_output.txt";
  std::string text;
  {
    auto outfile = open_output_file(filename);
    check(outfile.good(), "the compressed output file opens");
    for (int linenum = 0; linenum < 300000; linenum++) {
      const auto line =
          std::format("timestep {} cell {} value {:.6e}\n", linenum / 1000, linenum % 1000, linenum * 0.5);
      text += line;
      outfile << line;
      if (linenum % 1000 == 999) {
        outfile.flush();
      }
    }
    outfile.close();
    check(!outfile.fail(), "the compressed output file closes without an error");
  }

  check(read_all_text(filename) == text, "the compressed output file reads back as the written text");
}

// A per-rank estimator file has an empty header. Its first flush must write a frame, so that the file is a valid
// zstd file also when the job stops before the first text. A later empty flush adds no frame.
void test_zstd_output_empty_first_flush() {
  std::println("zstd output file with an empty first flush...");
  const std::string filename = "unittests_zstd_empty_flush.txt";
  const auto zstfilename = output_filepath(filename);
  {
    auto outfile = open_output_file(filename);
    outfile << "" << std::flush;
    const auto size_after_first_flush = std::filesystem::file_size(zstfilename);
    check(size_after_first_flush > 0, "the first empty flush writes a frame");
    check(read_all_text(filename).empty(), "the file of the open writer reads back as an empty text");
    outfile << std::flush;
    check(std::filesystem::file_size(zstfilename) == size_after_first_flush, "a second empty flush adds no frame");
    outfile << "timestep 0 modelgridindex 0\n" << std::flush;
    outfile.close();
  }
  check(read_all_text(filename) == "timestep 0 modelgridindex 0\n", "the text after the empty frame reads back");
}

// The combined estimator file starts with one empty zstd frame, and then holds one frame from each rank with
// text, one frame after the other. The file must read back as the texts of the frames in their order.
void test_zstd_frame_sequence() {
  std::println("zstd frame sequence...");
  const std::string filename = "unittests_zstd_frames.txt";
  const auto zstfilename = output_filepath(filename);
  std::string text;
  {
    std::ofstream outfile(zstfilename, std::ios::out | std::ios::trunc | std::ios::binary);
    const auto emptyframe = compress_to_zstd_frame({}, ZSTD_LEVEL_DEFAULT);
    outfile.write(emptyframe.data(), static_cast<std::streamsize>(emptyframe.size()));
    for (int rank = 0; rank < 5; rank++) {
      std::string ranktext;
      for (int cell = 0; cell < 1000; cell++) {
        ranktext += std::format("timestep 3 modelgridindex {} Te {:.6e}\n\n", (rank * 1000) + cell, cell * 0.5);
      }
      text += ranktext;
      const auto frame = compress_to_zstd_frame(ranktext, ZSTD_LEVEL_DEFAULT);
      outfile.write(frame.data(), static_cast<std::streamsize>(frame.size()));
    }
  }

  check(read_all_text(filename) == text, "the sequence of frames reads back as the texts in their order");
}
#endif

// The tests of the gas state run the initialisation of sn3d on a model with one cell, in a folder with a model
// atom of three oxygen ions. Each ion below the top ion has one line of each type of collisional rate: an
// effective collision strength, a forbidden line without a collision strength, and a permitted line. The
// ionisation potentials and the density give ion fractions from 0.03 to 0.7 at 8000 K. Four lines share a
// wavelength bin of the binned opacities, from 6187 to 6199 Angstroms: the lines of O I and O II between the levels
// 2 and 3, and the lines of O II and O III between the levels 1 and 2.
void write_gas_state_input_files(const std::filesystem::path& repository_data_folder) {
  constexpr int nphixspoints = 100;
  constexpr double nphixsnuincrement = 0.1;
  // sigma_bf = 1 Mb * (nu_edge / nu)^3
  std::string crosssection_table_mb;
  for (int point = 0; point < nphixspoints; point++) {
    crosssection_table_mb += std::format("{:.7e}\n", std::pow(1. + (point * nphixsnuincrement), -3.));
  }
  // after a header with the target level -1, the table lists the target levels and their probabilities
  std::string phixsdata = std::format("{}\n{}\n", nphixspoints, nphixsnuincrement);
  for (const auto* const table_header : {
           "8 2 -1 1 1 15.0\n2\n1 0.6\n2 0.4",
           "8 2 1 1 2 14.5",
           "8 2 1 1 3 12.5",
           "8 3 -1 2 1 17.0\n2\n1 0.7\n2 0.3",
           "8 3 1 2 2 16.0",
           "8 3 1 2 3 14.0",
       }) {
    phixsdata += std::format("{}\n{}", table_header, crosssection_table_mb);
  }
  const std::vector<std::pair<std::string_view, std::string>> input_files{
      {"compositiondata.txt", "1\n0\n0\n8 3 1 3 3 0.0 15.999\n"},
      {
          "adata.txt",
          "8 1 3 15.0\n1 0.0 5.0 0\n2 0.5 3.0 0\n3 2.5 1.0 0\n"
          "8 2 3 17.0\n1 0.0 4.0 0\n2 2.004 6.0 0\n3 4.007 2.0 0\n"
          "8 3 2 50.0\n1 0.0 1.0 0\n2 2.002 5.0 0\n",
      },
      {
          "transitiondata.txt",
          "8 1 3\n1 2 1.0e-2 1.5 1\n1 3 1.0e8 -1.0 0\n2 3 1.0 -2.0 1\n"
          "8 2 3\n1 2 1.0e-2 2.0 1\n1 3 1.0e8 -1.0 0\n2 3 1.0 -2.0 1\n"
          "8 3 1\n1 2 1.0e-2 1.0 1\n",
      },
      {"phixsdata_v2.txt", phixsdata},
      {
          "model.txt",
          "format_version 2\ncoordinates spherical1d\ncells_per_axis 1\nt_model_init_days 5.0\n"
          "vel_r_edges_kmps 0.0 150000.0\ncell_line_count 1\ncolumns inputcellid rho X_O_otherstable Ye\n0 8e-12 1.0 "
          "0.5\n",
      },
  };
  for (const auto& [filename, text] : input_files) {
    std::ofstream{std::string{filename}} << text;
  }
  // the data folder holds the decay data and the data of the non-thermal solver
  std::filesystem::create_directory_symlink(repository_data_folder, "data");
}

// The same sequence of calls as read_input_and_initialise_simulation() in sn3d.cc, without the packets
void initialise_one_cell_simulation() {
  globals::ntimesteps = 2;
  globals::tmin = 10. * DAY;
  globals::tmax = 11. * DAY;
  globals::simulation_continued_from_saved = false;

  read_atomicdata();
  chargetransfer::init();
  grid::read_ejecta_model();
  ratecoefficients_init();
  setup_timesteps();
  grid::init_grid();

  globals::timestep = 0;
  globals::lte_iteration = false;
}

// Give the cell T_e = T_R = T_J and W = 1, and the Saha-Boltzmann populations, as update_grid_cell() does for a
// thick cell. The cell is then thin, so the rates that follow are those of the NLTE solver and the thermal balance.
void set_cell_to_thermodynamic_equilibrium(const int nonemptymgi, const float T_e) {
  // the abundances and the density at the midpoint of the timestep, as update_grid() gives them
  const double t_mid = globals::timesteps[globals::timestep].mid;
  const auto nuc_massfrac_coeffs = decay::calc_nuc_massfrac_coeffs(t_mid, grid::get_lorentz_factor(nonemptymgi));
  decay::update_abundances(nonemptymgi, nuc_massfrac_coeffs);
  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  grid::set_rho(nonemptymgi, static_cast<float>(grid::get_rho_tmin(mgi) / pow3(t_mid / globals::tmin) /
                                                grid::get_lorentz_factor(nonemptymgi)));
  grid::set_nnetot(nonemptymgi);

  grid::Te_allcells[nonemptymgi] = T_e;
  grid::TR_allcells[nonemptymgi] = T_e;
  grid::TJ_allcells[nonemptymgi] = T_e;
  grid::W_allcells[nonemptymgi] = 1.F;
  grid::thick_allcells[nonemptymgi] = grid::CellThickness::THICK;
  nltepop_reset_cell(nonemptymgi);
  for (int element = 0; element < get_nelements(); element++) {
    calculate_cellpartfuncts(nonemptymgi, element);
  }
  calculate_ion_balance_nne(nonemptymgi);
  grid::thick_allcells[nonemptymgi] = grid::CellThickness::THIN;

  HeatingCoolingRates heatingcoolingrates{};
  nonthermal::calculate_deposition_rate_density(nonemptymgi, heatingcoolingrates,
                                                decay::calc_ana_emission_power_per_mass(nuc_massfrac_coeffs));
}

// n_lower / (n_upper * nne) in LTE, with the factor 2 of the spin states of the free electron
auto get_saha_lower_over_upper_per_nne(const double statweight_lower, const double statweight_upper,
                                       const double epsilon_trans, const float T_e) -> double {
  return statweight_lower / (2. * statweight_upper) * std::pow(H * H / (2 * PI * ME * KB * T_e), 1.5) *
         std::exp(epsilon_trans / (KB * T_e));
}

// The rates of the analytic formulae have no rounding other than double precision. The code stores the
// populations and nne as float. SAHACONST of constants.h is 1.6e-6 below the value that H, ME, and KB give.
constexpr double reltol_analytic = 1e-9;
constexpr double reltol_float_storage = 1e-6;
constexpr double reltol_saha_constant = 1e-5;
// RATECOEFF_INTEGRAL_ACCURACY of ratecoeff.cc and the integrals of thermalbalance.cc have a relative accuracy of
// 1e-3, so a ratio of two integrals has a relative accuracy of 2e-3
constexpr double reltol_ratio_of_integrals = 2e-3;

void test_saha_boltzmann_populations(const int nonemptymgi, const float T_e) {
  std::println("Saha-Boltzmann populations of ltepop.cc at T_e = {:g} K...", T_e);
  const double nne = grid::get_nne(nonemptymgi);
  for (int element = 0; element < get_nelements(); element++) {
    double nnelement = 0.;
    double nne_from_ions = 0.;
    for (int ion = 0; ion < get_nions(element); ion++) {
      const double nnion = get_nnion(nonemptymgi, element, ion);
      nnelement += nnion;
      nne_from_ions += (get_ionstage(element, ion) - 1) * nnion;
      check(nnion > 1e-6 * grid::get_elem_numberdens(nonemptymgi, element),
            "each ion has a significant population, so that the NLTE solver keeps it");
      const double groundpop = calculate_levelpop(nonemptymgi, element, ion, 0);
      for (int level = 1; level < get_nlevels(element, ion); level++) {
        check_close(calculate_levelpop(nonemptymgi, element, ion, level) / groundpop,
                    stat_weight(element, ion, level) / stat_weight(element, ion, 0) *
                        std::exp(-(epsilon(element, ion, level) - epsilon(element, ion, 0)) / (KB * T_e)),
                    reltol_float_storage, "the excited levels have the Boltzmann populations");
      }
      if (ion < get_nions(element) - 1) {
        check_close(groundpop / (calculate_levelpop(nonemptymgi, element, ion + 1, 0) * nne),
                    get_saha_lower_over_upper_per_nne(stat_weight(element, ion, 0), stat_weight(element, ion + 1, 0),
                                                      epsilon(element, ion + 1, 0) - epsilon(element, ion, 0), T_e),
                    reltol_saha_constant, "the ground levels of two ions have the Saha ratio");
      }
    }
    check_close(nnelement, grid::get_elem_numberdens(nonemptymgi, element), reltol_float_storage,
                "the ion populations sum to the element population");
    // find_converged_nne() has a fractional accuracy of 1e-3, and the charge sum changes less than nne
    check_close(nne_from_ions, nne, 2e-3, "the free electron density is the charge of the ions");
  }
}

// In LTE, the population flow of each process is equal to the flow of its inverse process
void test_detailed_balance_of_rates(const int nonemptymgi, const float T_e) {
  std::println("detailed balance of the rates of macroatom.cc and ratecoeff.cc in a Planck field...");
  const float nne = grid::get_nne(nonemptymgi);
  const double proper_time_since_explosion =
      globals::timesteps[globals::timestep].mid / grid::get_lorentz_factor(nonemptymgi);
  for (int element = 0; element < get_nelements(); element++) {
    for (int ion = 0; ion < get_nions(element); ion++) {
      for (int lower = 0; lower < get_nlevels(element, ion); lower++) {
        const double nnlower = calculate_levelpop(nonemptymgi, element, ion, lower);
        const double statweight_lower = stat_weight(element, ion, lower);
        const auto alltrans_startup = get_alltrans_startup(element, ion, lower);
        for (int alltransindex = alltrans_startup; alltransindex < alltrans_startup + get_nuptrans(element, ion, lower);
             alltransindex++) {
          const int upper = globals::alltrans.targetlevelindex[alltransindex];
          const double statweight_upper = stat_weight(element, ion, upper);
          const double epsilon_trans = epsilon(element, ion, upper) - epsilon(element, ion, lower);
          const double nnupper_boltzmann =
              nnlower * statweight_upper / statweight_lower * std::exp(-epsilon_trans / (KB * T_e));
          const float einstein_A = globals::alltrans.einstein_A[alltransindex];

          check_close(nnlower * col_excitation_ratecoeff(T_e, nne, epsilon_trans, statweight_upper, statweight_lower,
                                                         alltransindex),
                      nnupper_boltzmann * col_deexcitation_ratecoeff(T_e, nne, epsilon_trans, statweight_upper,
                                                                     statweight_lower, alltransindex),
                      reltol_analytic, "collisional excitation balances collisional de-excitation");

          check_close(nnlower * rad_excitation_ratecoeff(nonemptymgi, statweight_upper, einstein_A, epsilon_trans,
                                                         nnlower, nnupper_boltzmann, statweight_lower, alltransindex,
                                                         proper_time_since_explosion),
                      nnupper_boltzmann * rad_deexcitation_ratecoeff(epsilon_trans, einstein_A, statweight_upper,
                                                                     statweight_lower, nnupper_boltzmann, nnlower,
                                                                     proper_time_since_explosion),
                      reltol_analytic, "radiative excitation balances radiative de-excitation");
        }

        for (int phixstargetindex = 0; phixstargetindex < get_nphixstargets(element, ion, lower); phixstargetindex++) {
          const int upper = get_phixsupperlevel(element, ion, lower, phixstargetindex);
          const double epsilon_trans = get_phixs_threshold(element, ion, lower, phixstargetindex);
          const double saha_lower_over_upper_per_nne = get_saha_lower_over_upper_per_nne(
              statweight_lower, stat_weight(element, ion + 1, upper), epsilon_trans, T_e);

          check_close(saha_lower_over_upper_per_nne * nne *
                          col_ionisation_ratecoeff(T_e, nne, element, ion, lower, phixstargetindex, epsilon_trans),
                      col_recombination_ratecoeff(T_e, nne, element, ion + 1, lower, phixstargetindex, epsilon_trans),
                      reltol_saha_constant, "collisional ionisation balances three-body recombination");

          check_close(saha_lower_over_upper_per_nne * nne *
                          get_corrphotoioncoeff(element, ion, lower, phixstargetindex, nonemptymgi, false),
                      rad_recombination_ratecoeff(T_e, nne, element, ion + 1, lower, phixstargetindex),
                      reltol_ratio_of_integrals,
                      "photoionisation with stimulated recombination balances spontaneous recombination");
        }
      }
    }
  }

  if constexpr (NT_SCHEME != NonThermalScheme::NT_OFF) {
    for (int element = 0; element < get_nelements(); element++) {
      for (int ion = 0; ion < get_nions(element) - 1; ion++) {
        check(nonthermal::nt_ionisation_ratecoeff(nonemptymgi, element, ion) == 0.,
              "a cell without deposition has no non-thermal ionisation");
      }
    }
  }
}

void test_heating_and_cooling_rates(const int nonemptymgi) {
  std::println("heating rates of thermalbalance.cc and cooling rates of kpkt.cc...");
  if constexpr (!BFCOOLING_USELEVELPOPNOTIONPOP || USE_ION_BFHEATING_ESTIMATORS) {
    std::println("  no test of the bound-free heating, because the options do not give the LTE value");
  }
  HeatingCoolingRates heatingcoolingrates{};
  kpkt::calculate_cooling_rates(nonemptymgi, &heatingcoolingrates);
  const auto ion_cooling_contribs = kpkt::get_cell_ion_cooling_contribs(nonemptymgi);
  check_close(ion_cooling_contribs.back(),
              heatingcoolingrates.cooling_ff + heatingcoolingrates.cooling_fb + heatingcoolingrates.cooling_collisional,
              1e-12, "the cumulative cooling of the ions is the sum of the cooling processes");

  auto bfheatingcoeffs = std::vector<double>(get_includedlevels());
  calculate_bfheatingcoeffs(nonemptymgi, bfheatingcoeffs);
  double cumulative_cooling = 0.;
  for (int uniqueionindex = 0; uniqueionindex < get_includedions(); uniqueionindex++) {
    const auto [element, ion] = get_ionfromuniqueionindex(uniqueionindex);
    const auto ion_cooling = kpkt::calculate_ion_cooling_rates(nonemptymgi, element, ion);
    check(get_ionstage(element, ion) == 1 ? ion_cooling.ff == 0. : ion_cooling.ff > 0.,
          "only charged ions contribute to free-free cooling");
    cumulative_cooling += ion_cooling.ff + ion_cooling.fb + ion_cooling.collisional;
    check_close(ion_cooling_contribs[uniqueionindex], cumulative_cooling, 1e-12,
                "the cumulative cooling of each ion is the sum of its cooling processes");

    // With the whole upper ion population in place of the target level populations, the free-bound cooling
    // is above the LTE value. The bound-free heating estimators are zero before the first timestep.
    if constexpr (BFCOOLING_USELEVELPOPNOTIONPOP && !USE_ION_BFHEATING_ESTIMATORS) {
      if (ion < get_nions(element) - 1) {
        double heating_bf_ion = 0.;
        for (int level = 0; level < get_nlevels_ionising(element, ion); level++) {
          heating_bf_ion += calculate_levelpop(nonemptymgi, element, ion, level) *
                            bfheatingcoeffs[get_uniquelevelindex(element, ion, level)];
        }
        check_close(heating_bf_ion, ion_cooling.fb, reltol_ratio_of_integrals,
                    "the bound-free heating of each ion is equal to its free-bound cooling");
      }
    }
  }
}

void test_nlte_solution_is_saha_boltzmann(const int nonemptymgi) {
  // The oxygen atom has two excited levels in each of the first two ions. The third ion has one.
  constexpr int excited_levels = SINGLE_LEVEL_TOP_ION ? 4 : 5;
  constexpr int expected_nlte_levels = ION_NLEVELS_EXCITED_NLTE(8, 1) > 0 ? excited_levels : 0;
  const bool count_matches = globals::total_nlte_levels == expected_nlte_levels;
  check(count_matches, std::format("the oxygen atom has {} NLTE levels. The preset requires {}.",
                                   globals::total_nlte_levels, expected_nlte_levels));
  if (!count_matches) {
    return;
  }
  if (globals::total_nlte_levels == 0) {
    std::println("NLTE solution: no test, because the options give no NLTE levels");
    return;
  }
  std::println("NLTE solution of nltepop.cc in a Planck field...");
  std::vector<double> saha_boltzmann_levelpops;
  for (int element = 0; element < get_nelements(); element++) {
    for (int ion = 0; ion < get_nions(element); ion++) {
      for (int level = 0; level < get_nlevels(element, ion); level++) {
        saha_boltzmann_levelpops.push_back(calculate_levelpop(nonemptymgi, element, ion, level));
      }
    }
  }

  for (int element = 0; element < get_nelements(); element++) {
    solve_nlte_pops_element(element, nonemptymgi, globals::timestep, 0);
    check(elem_has_nlte_solution(nonemptymgi, element) && !elem_nlte_solve_fell_back_to_lte(nonemptymgi, element),
          "the NLTE solver gives a matrix solution");
    check(get_nlte_solution_range(nonemptymgi, element) == std::pair{0, get_nions(element) - 1},
          "the NLTE solution has all ions of the element");
  }

  // the photoionisation and the recombination rates are integrals, and the ion fractions depend on two of them
  for (int element = 0; element < get_nelements(); element++) {
    for (int ion = 0; ion < get_nions(element); ion++) {
      for (int level = 0; level < get_nlevels(element, ion); level++) {
        check_close(calculate_levelpop(nonemptymgi, element, ion, level),
                    saha_boltzmann_levelpops[get_uniquelevelindex(element, ion, level)], 2 * reltol_ratio_of_integrals,
                    "the NLTE level populations are the Saha-Boltzmann populations");
      }
    }
  }
}

void test_decay_energy_after_expansion(const int nonemptymgi) {
  // Co56 decays directly to a stable daughter. The power thus decreases exponentially.
  const double t_model = grid::get_t_model();
  const double t_end = t_model + (30. * DAY);
  const int nucindex_co56 = decay::get_nucindex(27, 56);
  const auto initial_power = decay::calc_ana_emission_power_per_mass(decay::calc_nuc_massfrac_coeffs(t_model, 1.));
  const double power_co56 = initial_power.gamma[nucindex_co56] + initial_power.positron[nucindex_co56];
  const double surviving_fraction = decay::calc_nuc_massfrac_coeffs(t_end, 1.).nuc_survivingfrac[nucindex_co56];
  const double decay_rate = -std::log(surviving_fraction) / (t_end - t_model);

  // The expansion reduces the energy of each decay by the factor t_decay / t_end.
  constexpr int nsteps = 200000;
  const double dt = (t_end - t_model) / nsteps;
  double energy_per_mass = 0.;
  for (int i = 0; i < nsteps; i++) {
    const double elapsed = (i + 0.5) * dt;
    energy_per_mass += power_co56 * std::exp(-decay_rate * elapsed) * (t_model + elapsed) / t_end * dt;
  }

  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  const float initial_co56_massfrac = grid::get_modelinitnucmassfrac(mgi, nucindex_co56);
  grid::set_modelinitnucmassfrac(mgi, nucindex_co56, 1.F);
  const auto energy_per_path = decay::calc_energy_per_massoftopnuc_decaypath_withexpansion(t_end, 1.);
  check(energy_per_mass > 0., "Co56 releases energy before the end of the interval");
  check_close(decay::get_modelcell_endecay_per_mass(nonemptymgi, energy_per_path), energy_per_mass, 1e-9,
              "the decay energy after expansion agrees with the integral of the power from the model time");
  grid::set_modelinitnucmassfrac(mgi, nucindex_co56, initial_co56_massfrac);
}

void test_decays_in_proper_time() {
  std::println("decays of decay.cc in the proper time...");
  const double t_model = grid::get_t_model();
  const double time_since_model = 5. * DAY;
  constexpr double lorentz_factor = 1.25;
  const auto nuc_survivingfrac_moving =
      decay::calc_nuc_massfrac_coeffs(t_model + time_since_model, lorentz_factor).nuc_survivingfrac;
  const auto nuc_survivingfrac_at_rest =
      decay::calc_nuc_massfrac_coeffs(t_model + time_since_model, 1.).nuc_survivingfrac;
  const int nucindex_ni56 = decay::get_nucindex(28, 56);
  check(nuc_survivingfrac_at_rest[nucindex_ni56] < 0.6, "a significant part of the Ni56 at rest decays");
  check_close(nuc_survivingfrac_moving[nucindex_ni56],
              std::pow(nuc_survivingfrac_at_rest[nucindex_ni56], 1. / lorentz_factor), 1e-12,
              "the decay rate of matter in motion is lower by the Lorentz factor");
}

void test_pellet_decays_in_proper_time(const int nonemptymgi) {
  std::println("decay times and energies of the pellets in the proper time...");
  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  const int nucindex_ni56 = decay::get_nucindex(28, 56);
  const float initial_ni56_massfrac = grid::get_modelinitnucmassfrac(mgi, nucindex_ni56);
  grid::set_modelinitnucmassfrac(mgi, nucindex_ni56, 1e-3F);
  const double t_model = grid::get_t_model();
  const double initial_tmin = globals::tmin;
  const double initial_tmax = globals::tmax;
  const double tmax_pellets = 40. * DAY;

  // matter in motion releases the same decay energy as matter at rest in a time interval shorter by the Lorentz factor
  constexpr double lorentz_factor_moving = 1.25;
  globals::tmin = std::lerp(t_model, initial_tmin, 1. / lorentz_factor_moving);
  globals::tmax = std::lerp(t_model, tmax_pellets, 1. / lorentz_factor_moving);
  const auto energy_per_massoftopnuc_at_rest = decay::calc_energy_per_massoftopnuc_decaypath(1.);
  globals::tmin = initial_tmin;
  globals::tmax = tmax_pellets;
  const auto energy_per_massoftopnuc_moving = decay::calc_energy_per_massoftopnuc_decaypath(lorentz_factor_moving);
  for (auto decaypathindex = 0ZU; decaypathindex < energy_per_massoftopnuc_at_rest.size(); decaypathindex++) {
    check_close(energy_per_massoftopnuc_moving[decaypathindex], energy_per_massoftopnuc_at_rest[decaypathindex], 1e-9,
                "the decay energy of matter in motion is that of a time interval shorter by the Lorentz factor");
  }

  // the outer velocity of the model is 1.5e10 cm/s, and the volume average of v^2 in a sphere is 3/5 of the maximum.
  // A Cartesian grid approximates the sphere, thus the tolerance is 1e-3.
  const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);
  check_close(lorentz_factor,
              USE_COMOVING_DENSITY_AND_PROPER_TIME ? 1. / std::sqrt(1. - (0.6 * pow2(1.5e10 / CLIGHT))) : 1., 1e-3,
              "the Lorentz factor of the cell uses the volume average of v^2");

  const auto get_endecay_per_mass_until = [&](const double tmax) {
    globals::tmax = tmax;
    return decay::get_modelcell_endecay_per_mass(nonemptymgi,
                                                 decay::calc_energy_per_massoftopnuc_decaypath(lorentz_factor));
  };
  const double t_split = 15. * DAY;
  const double endecay_per_mass_until_split = get_endecay_per_mass_until(t_split);
  const double expected_energy_fraction_before_split =
      endecay_per_mass_until_split / get_endecay_per_mass_until(tmax_pellets);

  auto energy_per_massoftopnuc_decaypath_max_over_cells = decay::calc_energy_per_massoftopnuc_decaypath(lorentz_factor);
  if constexpr (USE_COMOVING_DENSITY_AND_PROPER_TIME) {
    // a higher maximum, e.g. of a different cell, must not change the distribution of the pellets
    for (auto decaypathindex = 0ZU; decaypathindex < energy_per_massoftopnuc_decaypath_max_over_cells.size();
         decaypathindex++) {
      energy_per_massoftopnuc_decaypath_max_over_cells[decaypathindex] *= 1. + static_cast<double>(decaypathindex % 3);
    }
  }
  constexpr int npellets = 200000;
  double energy_sum = 0.;
  double energy_sum_before_split = 0.;
  for (int pellet_index = 0; pellet_index < npellets; pellet_index++) {
    Packet pkt{};
    get_rngstate(pkt).seed64(pellet_index);
    decay::setup_radioactive_pellet(1., nonemptymgi, pkt, energy_per_massoftopnuc_decaypath_max_over_cells);
    energy_sum += pkt.e_cmf;
    if (pkt.tdecay < t_split) {
      energy_sum_before_split += pkt.e_cmf;
    }
  }
  if constexpr (!UNIFORM_PELLET_ENERGIES) {
    check_close(energy_sum / npellets, 1., 0.02, "the pellets hold the decay energy of the cell");
  }
  check_close(energy_sum_before_split / energy_sum, expected_energy_fraction_before_split, 0.02,
              "the pellets release the decay energy at the correct times");
  globals::tmax = initial_tmax;
  grid::set_modelinitnucmassfrac(mgi, nucindex_ni56, initial_ni56_massfrac);
}

// With RPKT_USE_BINNED_OPACITIES, a packet that a line emitted must not interact with that line again. While the
// packet is in the bin of the line, the bin walk passes the lines ahead of the packet one by one with their Sobolev
// optical depths (see get_possible_event_expansion_opacity() in rpkt.cc). The test measures the optical depth of a
// step of the walk as the threshold of tau_rnd between an event and no event. It compares the threshold with the sum
// of the Sobolev optical depths of the lines that the step reaches, for one step to the red edge of the bin and for
// the same path in two steps. It also checks the line position after a step, after a line event, and after a step
// that passes the red edge of the bin. The packet starts at the origin, where the comoving frame is the rest frame,
// and moves outwards, so its comoving frequency decreases along the path.
void test_binned_transport_after_line_emission(const int nonemptymgi, const std::span<const double> levelpops) {
  if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES && RPKT_USE_BINNED_OPACITIES) {
    std::println("binned transport after a line emission...");
    const double t_mid = globals::timesteps[globals::timestep].mid;
    const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);

    // the Sobolev optical depth of a line at the proper time of the resonance, as get_possible_event() calculates it
    const auto get_tau_line = [&](const int lineindex, const double proper_time_since_explosion) {
      const double n_l = levelpops[globals::linelist.uniquelevelindex_lower[lineindex]];
      const double n_u = levelpops[globals::linelist.uniquelevelindex_upper[lineindex]];
      return std::max(((globals::linelist.B_lu[lineindex] * n_l) - (globals::linelist.B_ul[lineindex] * n_u)) *
                          HCLIGHTOVERFOURPI * proper_time_since_explosion,
                      0.);
    };
    const auto get_bin_of_line = [](const int lineindex) {
      return get_linearbinindex(1e8 * CLIGHT / globals::linelist.nu[lineindex], expopac_lambdamin, expopac_deltalambda);
    };

    // the emitting line is the line with the largest sum of the optical depths of the lines after it in its bin, so
    // that the walk passes lines ahead of the packet
    int emitting_lineindex = -1;
    double largest_tau_after_line = -1.;
    for (int lineindex = 0; lineindex < globals::nlines; lineindex++) {
      const auto binindex_line = get_bin_of_line(lineindex);
      if (binindex_line < 0 || binindex_line >= expopac_nbins ||
          get_tau_line(lineindex, t_mid / lorentz_factor) <= 0.) {
        continue;
      }
      double tau_after_line = 0.;
      for (int lineindex_after = lineindex + 1;
           lineindex_after < globals::nlines && get_bin_of_line(lineindex_after) == binindex_line; lineindex_after++) {
        tau_after_line += get_tau_line(lineindex_after, t_mid / lorentz_factor);
      }
      if (tau_after_line > largest_tau_after_line) {
        emitting_lineindex = lineindex;
        largest_tau_after_line = tau_after_line;
      }
    }
    assert_always(emitting_lineindex >= 0);
    check(largest_tau_after_line > 0., "the test atom has two lines with optical depth in one wavelength bin");
    const double nu_emitting_line = globals::linelist.nu[emitting_lineindex];
    const auto binindex = get_bin_of_line(emitting_lineindex);
    const double nu_lower = get_expopac_bin_nu_lower(binindex);
    const double nu_upper = get_expopac_bin_nu_upper(binindex);
    std::println(
        "  emitting line {} at {:.2f} Angstroms in bin {} ({:.0f} to {:.0f} Angstroms), optical depth of the "
        "lines after it {:.4e}",
        emitting_lineindex, 1e8 * CLIGHT / nu_emitting_line, binindex, 1e8 * CLIGHT / nu_upper, 1e8 * CLIGHT / nu_lower,
        largest_tau_after_line);

    const Vec3d dir{1., 0., 0.};
    const auto make_packet = [&](const Vec3d& pos, const double prop_time, const double nu_cmf, const int next_trans) {
      Packet pkt{};
      pkt.type = TYPE_RPKT;
      pkt.pos = pos;
      pkt.dir = dir;
      pkt.prop_time = prop_time;
      pkt.nu_rf = nu_emitting_line;
      pkt.nu_cmf = nu_cmf;
      pkt.e_rf = 1.;
      pkt.e_cmf = 1.;
      pkt.next_trans = next_trans;
      return pkt;
    };

    // The step of a packet that ends where the first-order Doppler shift gives the comoving frequency nu_cmf_end.
    // With pos = x dir at the time t, nu_cmf = nu_rf (1 - x / (c t)). Returns the abort distance, the comoving
    // frequency at the abort distance, and the frequency change per unit distance, as do_rpkt_step() defines them.
    struct PacketStep {
      double abort_dist;
      double nu_cmf_abort;
      double dnu_on_dl;
    };
    const auto make_step = [&](const Packet& pkt, const double nu_cmf_end) {
      const double x_start = pkt.pos[0];
      const double velocity_on_c_at_step_end = 1. - (nu_cmf_end / pkt.nu_rf);
      const double abort_dist =
          ((velocity_on_c_at_step_end * CLIGHT * pkt.prop_time) - x_start) / (1. - velocity_on_c_at_step_end);
      assert_always(abort_dist > 0.);
      const Vec3d abort_pos{x_start + abort_dist, 0., 0.};
      const double abort_time = pkt.prop_time + (abort_dist / CLIGHT_PROP);
      const double nu_cmf_abort = pkt.nu_rf * calculate_doppler_nucmf_on_nurf(abort_pos, dir, abort_time);
      return PacketStep{
          .abort_dist = abort_dist,
          .nu_cmf_abort = nu_cmf_abort,
          .dnu_on_dl = (nu_cmf_abort - pkt.nu_cmf) / abort_dist,
      };
    };
    // the packet at the end of a step without an event
    const auto move_to_step_end = [&](Packet pkt, const PacketStep& step) {
      pkt.pos[0] += step.abort_dist;
      pkt.prop_time += step.abort_dist / CLIGHT_PROP;
      pkt.nu_cmf = step.nu_cmf_abort;
      return pkt;
    };

    // the sum of the Sobolev optical depths of the lines from the line position of the packet that the step reaches
    const auto tau_lines_of_step = [&](const Packet& pkt, const PacketStep& step) {
      double tau_sum = 0.;
      for (int lineindex = pkt.next_trans;
           lineindex < globals::nlines && globals::linelist.nu[lineindex] >= step.nu_cmf_abort; lineindex++) {
        const double dist_line =
            get_linedistance(pkt.prop_time, pkt.nu_cmf, globals::linelist.nu[lineindex], step.dnu_on_dl);
        tau_sum += get_tau_line(lineindex, (pkt.prop_time + (dist_line / CLIGHT_PROP)) / lorentz_factor);
      }
      return tau_sum;
    };

    const ContinuumOpacity no_continuum_opacity{};
    const auto walk_finds_event = [&](const Packet& pkt_start, const PacketStep& step, const double tau_rnd) {
      Packet pkt = pkt_start;
      MacroAtomState mastate{};
      const auto [edist, event_is_boundbound] =
          get_possible_event_expansion_opacity(nonemptymgi, pkt, no_continuum_opacity, mastate, tau_rnd,
                                               step.abort_dist, step.nu_cmf_abort, step.dnu_on_dl, 1.);
      const bool found = edist < std::numeric_limits<double>::max();
      check(!found || event_is_boundbound, "an event of the bin walk without continuum opacity is bound-bound");
      return found;
    };

    // the optical depth of the bin walk over a step: the walk finds an event for a smaller tau_rnd and no event for a
    // larger one
    const auto walk_optical_depth = [&](const Packet& pkt_start, const PacketStep& step) {
      double tau_lower = 0.;
      double tau_upper = 1.;
      int ndoublings = 0;
      while (walk_finds_event(pkt_start, step, tau_upper)) {
        tau_upper *= 2.;
        ndoublings++;
        assert_always(ndoublings < 1000);
      }
      for (int iteration = 0; iteration < 100; iteration++) {
        const double tau_mid = (tau_lower + tau_upper) / 2.;
        if (walk_finds_event(pkt_start, step, tau_mid)) {
          tau_lower = tau_mid;
        } else {
          tau_upper = tau_mid;
        }
      }
      return (tau_lower + tau_upper) / 2.;
    };

    // the bisection resolves the optical depth to about 1e-30
    constexpr double tolerance = 1e-9;
    const auto check_close_tau = [&](const double tau_walk, const double tau_expected, const std::string_view text) {
      check(std::abs(tau_walk - tau_expected) <= (tolerance * tau_expected) + 1e-20, text);
    };

    // one step from the emission to just before the red edge of the bin
    const auto pkt_emitted = make_packet({0., 0., 0.}, t_mid, nu_emitting_line, emitting_lineindex + 1);
    const double nu_cmf_near_red_edge = nu_lower + (1e-3 * (nu_emitting_line - nu_lower));
    const auto step_to_red_edge = make_step(pkt_emitted, nu_cmf_near_red_edge);
    const double tau_lines_ahead = walk_optical_depth(pkt_emitted, step_to_red_edge);
    const double tau_lines_ahead_expected = tau_lines_of_step(pkt_emitted, step_to_red_edge);
    std::println("  optical depth to the red edge of the bin: walk {:.8e}, lines ahead of the packet {:.8e}",
                 tau_lines_ahead, tau_lines_ahead_expected);
    check(tau_lines_ahead_expected > 0., "a line with optical depth is ahead of the packet in its bin");
    check_close_tau(tau_lines_ahead, tau_lines_ahead_expected,
                    "the bin walk after a line emission sums the Sobolev optical depths of the lines ahead");

    // the walk from the binned opacity would include the emitting line and give a different optical depth
    auto pkt_binned = pkt_emitted;
    pkt_binned.next_trans = -1;
    const double tau_binned = walk_optical_depth(pkt_binned, step_to_red_edge);
    const auto kappa_bin = expansionopacities[(nonemptymgi * expopac_nbins) + binindex];
    check(kappa_bin > 0.F, "the binned opacity of the bin of the emitting line is positive");
    check(std::abs(tau_binned - tau_lines_ahead) > tolerance * tau_binned,
          "the walk from the binned opacity differs from the walk from the line position");

    // the same path in two steps. The first step ends between the emitting line and the first line after it, so the
    // second step reaches that line.
    const double nu_first_line_ahead = globals::linelist.nu[emitting_lineindex + 1];
    check(nu_first_line_ahead < nu_emitting_line && nu_first_line_ahead > nu_cmf_near_red_edge,
          "the first line after the emitting line is ahead of the packet in the bin");
    const auto step_inside_bin = make_step(pkt_emitted, (nu_emitting_line + nu_first_line_ahead) / 2.);
    const double tau_first_step = walk_optical_depth(pkt_emitted, step_inside_bin);
    check_close_tau(tau_first_step, tau_lines_of_step(pkt_emitted, step_inside_bin),
                    "a step that ends inside the bin sums the lines that the packet reaches");

    // the step ends inside the bin without an event, so the packet keeps its line position
    auto pkt_inside_bin = pkt_emitted;
    MacroAtomState mastate{};
    const auto [edist_no_event, event_is_boundbound_no_event] = get_possible_event_expansion_opacity(
        nonemptymgi, pkt_inside_bin, no_continuum_opacity, mastate, 1e30, step_inside_bin.abort_dist,
        step_inside_bin.nu_cmf_abort, step_inside_bin.dnu_on_dl, 1.);
    check(edist_no_event == std::numeric_limits<double>::max() && !event_is_boundbound_no_event,
          "a very large tau_rnd gives no event");
    check(pkt_inside_bin.next_trans == emitting_lineindex + 1,
          "the packet keeps its line position after a step that ends before the next line");

    pkt_inside_bin = move_to_step_end(pkt_inside_bin, step_inside_bin);
    const auto second_step_inside_bin = make_step(pkt_inside_bin, nu_cmf_near_red_edge);
    const double tau_second_step = walk_optical_depth(pkt_inside_bin, second_step_inside_bin);
    check_close_tau(tau_second_step, tau_lines_of_step(pkt_inside_bin, second_step_inside_bin),
                    "the second step sums the lines ahead of the packet");
    std::println("  the same path in two steps: {:.8e} + {:.8e} = {:.8e}", tau_first_step, tau_second_step,
                 tau_first_step + tau_second_step);
    check_close_tau(tau_first_step + tau_second_step, tau_lines_ahead,
                    "the optical depth of the path is the same in one step and in two steps");

    // a line event sets the line position after the line of the event
    auto pkt_line_event = pkt_emitted;
    const auto [edist_line_event, event_is_boundbound_line_event] = get_possible_event_expansion_opacity(
        nonemptymgi, pkt_line_event, no_continuum_opacity, mastate, 1e-30, step_to_red_edge.abort_dist,
        step_to_red_edge.nu_cmf_abort, step_to_red_edge.dnu_on_dl, 1.);
    check(event_is_boundbound_line_event && edist_line_event > 0. && edist_line_event < step_to_red_edge.abort_dist,
          "a very small tau_rnd gives a line event at the first line ahead of the packet");
    check(mastate.activatingline == emitting_lineindex + 1 && pkt_line_event.next_trans == emitting_lineindex + 2,
          "a line event sets the line position after the line of the event");

    // a step past the red edge of the bin ends the exclusion
    auto pkt_past_edge = pkt_inside_bin;
    const auto step_past_edge = make_step(pkt_past_edge, nu_lower - ((nu_upper - nu_lower) / 2.));
    check(step_past_edge.nu_cmf_abort < nu_lower, "the step ends in the next bin");
    const auto [edist_past_edge, event_is_boundbound_past_edge] = get_possible_event_expansion_opacity(
        nonemptymgi, pkt_past_edge, no_continuum_opacity, mastate, 1e30, step_past_edge.abort_dist,
        step_past_edge.nu_cmf_abort, step_past_edge.dnu_on_dl, 1.);
    check(edist_past_edge == std::numeric_limits<double>::max() && !event_is_boundbound_past_edge,
          "a very large tau_rnd gives no event over two bins");
    check(pkt_past_edge.next_trans == -1, "the line position is -1 after the packet passes the red edge of the bin");

    // in an empty or a thick cell, the packet passes lines without the walk and keeps its line position. The walk then
    // starts at the first line at or below the comoving frequency, so the passed line gives no optical depth.
    check(get_tau_line(emitting_lineindex + 1, t_mid / lorentz_factor) > 0.,
          "the first line after the emitting line has a positive optical depth");
    const double nu_cmf_past_first_line = nu_first_line_ahead - (1e-3 * (nu_first_line_ahead - nu_cmf_near_red_edge));
    const auto pkt_past_first_line =
        make_packet({CLIGHT * t_mid * (1. - (nu_cmf_past_first_line / nu_emitting_line)), 0., 0.}, t_mid,
                    nu_cmf_past_first_line, emitting_lineindex + 1);
    const auto step_past_first_line = make_step(pkt_past_first_line, nu_cmf_near_red_edge);
    auto pkt_after_first_line = pkt_past_first_line;
    pkt_after_first_line.next_trans = emitting_lineindex + 2;
    const double tau_lines_after_first_line = tau_lines_of_step(pkt_after_first_line, step_past_first_line);
    check(tau_lines_of_step(pkt_past_first_line, step_past_first_line) > tau_lines_after_first_line + 1e-12,
          "the passed line would add optical depth at a distance of zero");
    check_close_tau(walk_optical_depth(pkt_past_first_line, step_past_first_line), tau_lines_after_first_line,
                    "a line that the packet passed in an empty cell gives no optical depth");

    // after an empty or a thick cell, the line position can be from a line of another bin. The walk then uses the
    // binned opacity.
    int lineindex_other_bin = -1;
    for (int lineindex = 0; lineindex < globals::nlines; lineindex++) {
      if (get_bin_of_line(lineindex) != binindex) {
        lineindex_other_bin = lineindex;
        break;
      }
    }
    assert_always(lineindex_other_bin >= 0);
    auto pkt_position_other_bin = pkt_emitted;
    pkt_position_other_bin.next_trans = lineindex_other_bin + 1;
    const double tau_position_other_bin = walk_optical_depth(pkt_position_other_bin, step_to_red_edge);
    check_close_tau(tau_position_other_bin, tau_binned,
                    "a line position from another bin gives the walk from the binned opacity");
    const auto [edist_other_bin, event_is_boundbound_other_bin] = get_possible_event_expansion_opacity(
        nonemptymgi, pkt_position_other_bin, no_continuum_opacity, mastate, 1e30, step_to_red_edge.abort_dist,
        step_to_red_edge.nu_cmf_abort, step_to_red_edge.dnu_on_dl, 1.);
    check(edist_other_bin == std::numeric_limits<double>::max() && !event_is_boundbound_other_bin &&
              pkt_position_other_bin.next_trans == -1,
          "the walk resets a line position from another bin");
  }
}

// With THERMAL_EMISSION_AT_LINE_FREQUENCIES, the thermal emission of the cell selects a line i with a probability
// proportional to P gamma nu_i B_nu(nu_i, T_e) (1 - exp(-tau_i)) / (c t_mid rho), where P is the thermalisation
// probability, and the continuum of a bin with a probability proportional to kappa_cont B_nu(nu_mid) delta_nu. The
// test compares the counts of the sampled lines and bins with these weights. It also checks that a line emission has
// the frequency of its line and that a continuum emission is uniform within its bin.
void test_thermal_emission_at_line_frequencies(const int nonemptymgi) {
  if constexpr (THERMAL_EMISSION_AT_LINE_FREQUENCIES) {
    std::println("thermal emission at the line frequencies...");

    // the sampler reads the level populations from the cell cache, which only sn3d.cc sets up
    std::vector<double> levelpops(get_includedlevels());
    for (int element = 0; element < get_nelements(); element++) {
      for (int ion = 0; ion < get_nions(element); ion++) {
        const auto uniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
        for (int level = 0; level < get_nlevels(element, ion); level++) {
          levelpops[uniquelevelindexstart + level] = calculate_levelpop(nonemptymgi, element, ion, level);
        }
      }
    }
    // get_cellcache() selects the slot by the rank in the node or by the cell
    reserve_resize(globals::cellcache, static_cast<size_t>(std::max(globals::node_nprocs, nonemptymgi + 1)));
    auto& cacheslot = get_cellcache(nonemptymgi);
    cacheslot.nonemptymgi = nonemptymgi;
    cacheslot.alllevels_pops = levelpops;

    calculate_binned_opacities(nonemptymgi);

    const double t_mid = globals::timesteps[globals::timestep].mid;
    const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);
    const double rho = grid::get_rho(nonemptymgi);
    const auto T_e = grid::Te_allcells[nonemptymgi];
    const double thermalisation_probability = RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value_or(0.F);

    // the expected thermal emission per unit mass of each line and of the continuum of each bin [erg/s/sr/g]
    std::vector<double> line_weights(globals::nlines, 0.);
    std::vector<int> nlines_in_bin(expopac_nbins, 0);
    for (int lineindex = 0; lineindex < globals::nlines; lineindex++) {
      const double nu_line = globals::linelist.nu[lineindex];
      const double lambda_line = 1e8 * CLIGHT / nu_line;
      if (lambda_line < expopac_lambdamin || lambda_line >= expopac_lambdamax) {
        continue;  // outside the wavelength bins
      }
      nlines_in_bin[get_linearbinindex(lambda_line, expopac_lambdamin, expopac_deltalambda)]++;
      const double n_l = levelpops[globals::linelist.uniquelevelindex_lower[lineindex]];
      const double n_u = levelpops[globals::linelist.uniquelevelindex_upper[lineindex]];
      const double tau_line = ((globals::linelist.B_lu[lineindex] * n_l) - (globals::linelist.B_ul[lineindex] * n_u)) *
                              HCLIGHTOVERFOURPI * t_mid / lorentz_factor;
      line_weights[lineindex] = thermalisation_probability * lorentz_factor * nu_line * radfield::planck(nu_line, T_e) *
                                -std::expm1(-tau_line) / (CLIGHT * t_mid * rho);
    }
    std::vector<double> continuum_weights(expopac_nbins, 0.);
    for (auto binindex = 0Z; binindex < expopac_nbins; binindex++) {
      const double nu_lower = get_expopac_bin_nu_lower(binindex);
      const double nu_upper = get_expopac_bin_nu_upper(binindex);
      const double nu_mid = (nu_upper + nu_lower) / 2.;
      continuum_weights[binindex] = calculate_kappa_continuum_true_absorption(nonemptymgi, nu_mid) *
                                    radfield::planck(nu_mid, T_e) * (nu_upper - nu_lower);
    }
    const double line_weight_total = std::ranges::fold_left(line_weights, 0., std::plus{});
    const double continuum_weight_total = std::ranges::fold_left(continuum_weights, 0., std::plus{});
    check(line_weight_total > 0. && continuum_weight_total > 0.,
          "the test cell has thermal emission from the lines and from the continuum");
    // with THERMAL_EMISSION_LINES_PER_SEGMENT = 2, this bin has two segments of two lines
    check(std::ranges::max(nlines_in_bin) == 4, "the test atom has four lines in one wavelength bin");
    const double total_weight = line_weight_total + continuum_weight_total;

    constexpr int nsamples = 1000000;
    rngstate_type rngstate{27182};
    std::vector<int> line_counts(globals::nlines, 0);
    std::vector<int> continuum_counts(expopac_nbins, 0);
    std::vector<double> continuum_offset_sums(expopac_nbins, 0.);
    bool line_frequencies_exact = true;
    bool continuum_within_bins = true;
    for (int n = 0; n < nsamples; n++) {
      const auto [nu_cmf, lineindex] = sample_thermal_emission(nonemptymgi, rngstate);
      if (lineindex >= 0) {
        line_counts[lineindex]++;
        line_frequencies_exact = line_frequencies_exact && (nu_cmf == globals::linelist.nu[lineindex]);
      } else {
        const auto binindex = get_linearbinindex(1e8 * CLIGHT / nu_cmf, expopac_lambdamin, expopac_deltalambda);
        if (binindex < 0 || binindex >= expopac_nbins) {
          continuum_within_bins = false;
          continue;
        }
        continuum_counts[binindex]++;
        const double nu_lower = get_expopac_bin_nu_lower(binindex);
        continuum_offset_sums[binindex] += (nu_cmf - nu_lower) / (get_expopac_bin_nu_upper(binindex) - nu_lower);
      }
    }
    check(line_frequencies_exact, "each line emission has the frequency of its line");
    check(continuum_within_bins, "each continuum emission is within the wavelength bins");

    // the counts are Poisson variables, so a difference of six standard deviations is an error
    constexpr double nsigma = 6.;
    bool line_counts_match = true;
    for (int lineindex = 0; lineindex < globals::nlines; lineindex++) {
      const double expected = nsamples * line_weights[lineindex] / total_weight;
      std::println("  line {} at {:.1f} Angstroms: expected {:.1f} samples, got {}", lineindex,
                   1e8 * CLIGHT / globals::linelist.nu[lineindex], expected, line_counts[lineindex]);
      line_counts_match =
          line_counts_match && (std::abs(line_counts[lineindex] - expected) <= (nsigma * std::sqrt(expected)) + 1.);
    }
    check(line_counts_match, "the sampler selects each line with the probability of its thermal emission");

    const int continuum_count_total = std::ranges::fold_left(continuum_counts, 0, std::plus{});
    const double continuum_expected_total = nsamples * continuum_weight_total / total_weight;
    std::println("  continuum: expected {:.1f} samples, got {}", continuum_expected_total, continuum_count_total);
    check(std::abs(continuum_count_total - continuum_expected_total) <= (nsigma * std::sqrt(continuum_expected_total)),
          "the sampler selects the continuum with the probability of its thermal emission");

    bool continuum_bin_counts_match = true;
    bool continuum_uniform_within_bins = true;
    for (auto binindex = 0Z; binindex < expopac_nbins; binindex++) {
      const double expected = nsamples * continuum_weights[binindex] / total_weight;
      // a bin with few samples has a Poisson count that is not close to a normal variable
      if (expected >= 25.) {
        continuum_bin_counts_match = continuum_bin_counts_match &&
                                     (std::abs(continuum_counts[binindex] - expected) <= nsigma * std::sqrt(expected));
      }
      // the standard error of the mean of a uniform variable on [0, 1) is 1 / sqrt(12 n)
      const auto count = continuum_counts[binindex];
      if (count >= 100) {
        continuum_uniform_within_bins =
            continuum_uniform_within_bins &&
            (std::abs((continuum_offset_sums[binindex] / count) - 0.5) <= nsigma / std::sqrt(12. * count));
      }
    }
    check(continuum_bin_counts_match, "the continuum emission of each bin follows kappa times the Planck function");
    check(continuum_uniform_within_bins, "the continuum emission is uniform within each bin");

    // the cell cache slot refers to levelpops, so this test runs while levelpops exists
    test_binned_transport_after_line_emission(nonemptymgi, levelpops);
    globals::cellcache.clear();
  }
}

// The line search of RPKT_USE_BINNED_OPACITIES with a macro atom. The bins that the packet crosses only in part must
// give an event at the Sobolev optical depths of the lines on the path. A complete bin must give an event at the
// optical depth of the bin.
void test_line_search_in_opacity_bins(const int nonemptymgi) {
  std::println("line search in the opacity bins...");
  if constexpr (RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.has_value()) {
    return;  // this mode does not trace the lines
  }
  constexpr auto nu_of_binposition = [](const double binposition) {
    return 1e8 * CLIGHT / (expopac_lambdamin + (binposition * expopac_deltalambda));
  };
  // the position of each line in bin widths from expopac_lambdamin, and its Sobolev optical depth
  constexpr auto first_bin = 247;
  constexpr auto last_bin = static_cast<double>(expopac_nbins - 1);
  constexpr std::array line_binposition{247.2, 247.6, 248.5, 249.3, 249.7, last_bin + 0.25, last_bin + 1.25};
  constexpr std::array line_tau{3., 0.5, 5., 0.4, 2., 1., 5.};
  constexpr auto nlines = std::ssize(line_tau);

  const double prop_time = globals::timesteps[globals::timestep].mid;
  const double proper_time = prop_time / grid::get_lorentz_factor(nonemptymgi);
  MPI_shared_array<double> line_nu(nlines);
  MPI_shared_array<int> line_elementindex(nlines);
  MPI_shared_array<float> line_B_ul(nlines);
  MPI_shared_array<float> line_B_lu(nlines);
  MPI_shared_array<float> bin_kappa(expopac_nbins * grid::get_nonempty_npts_model());
  for (int lineindex = 0; lineindex < nlines; lineindex++) {
    line_nu[lineindex] = nu_of_binposition(line_binposition[lineindex]);
    line_B_ul[lineindex] = 0.F;
    // each level has a population of one
    line_B_lu[lineindex] = static_cast<float>(line_tau[lineindex] / (HCLIGHTOVERFOURPI * proper_time));
  }
  // the binned optical depth of a complete bin with the EXPANSION weights
  std::vector<double> bin_tau(expopac_nbins, 0.);
  for (int lineindex = 0; lineindex < nlines; lineindex++) {
    if (const auto binindex = static_cast<ptrdiff_t>(line_binposition[lineindex]); binindex < expopac_nbins) {
      bin_tau[binindex] += 1. - std::exp(-line_tau[lineindex]);
    }
  }
  for (ptrdiff_t binindex = 0; binindex < expopac_nbins; binindex++) {
    const double nu_lower = get_expopac_bin_nu_lower(binindex);
    const double path_of_bin = CLIGHT * prop_time * (get_expopac_bin_nu_upper(binindex) - nu_lower) / nu_lower;
    bin_kappa[(nonemptymgi * expopac_nbins) + binindex] =
        static_cast<float>(bin_tau[binindex] / (grid::get_rho(nonemptymgi) * path_of_bin));
  }

  // use the lines of the test, and keep the state of the simulation
  auto saved_linelist = std::move(globals::linelist);
  auto saved_expansionopacities = std::move(expansionopacities);
  auto saved_cellcache = std::exchange(globals::cellcache, std::vector<globals::CellCache>(1));
  const int saved_nlines = std::exchange(globals::nlines, static_cast<int>(nlines));
  MPI_shared_array<int> line_ionindex(nlines);
  MPI_shared_array<int> line_uniquelevelindex_lower(nlines);
  MPI_shared_array<int> line_uniquelevelindex_upper(nlines);
  std::vector<double> levelpops(get_includedlevels(), 1.);
  globals::linelist = globals::TransitionLines{
      .nu = std::move(line_nu),
      .elementindex = std::move(line_elementindex),
      .ionindex = std::move(line_ionindex),
      .uniquelevelindex_lower = std::move(line_uniquelevelindex_lower),
      .uniquelevelindex_upper = std::move(line_uniquelevelindex_upper),
      .B_ul = std::move(line_B_ul),
      .B_lu = std::move(line_B_lu),
  };
  expansionopacities = std::move(bin_kappa);
  auto& cacheslot = get_cellcache(nonemptymgi);
  cacheslot.nonemptymgi = nonemptymgi;
  cacheslot.alllevels_pops = levelpops;

  // A packet moves from binposition_start to binposition_abort with the optical depth target tau_rnd.
  // Return the ratio of the event distance to the abort distance, and the index of the line or -1 for no line event.
  const auto find_event = [&](const double binposition_start, const double binposition_abort, const double tau_rnd,
                              const double tau_cont = 0., const int next_trans = -1) -> std::pair<double, int> {
    Packet pkt{};
    pkt.pos = {0., 0., 0.};
    pkt.dir = {1., 0., 0.};
    pkt.prop_time = prop_time;
    pkt.nu_cmf = nu_of_binposition(binposition_start);
    pkt.nu_rf = pkt.nu_cmf;
    pkt.e_cmf = 1.;
    pkt.e_rf = 1.;
    pkt.next_trans = next_trans;
    const double nu_cmf_abort = nu_of_binposition(binposition_abort);
    const double dnu_on_dl = -pkt.nu_cmf / (CLIGHT * prop_time);
    const double abort_dist = get_linedistance(prop_time, pkt.nu_cmf, nu_cmf_abort, dnu_on_dl);
    ContinuumOpacity chi_rpkt_cont{false};
    chi_rpkt_cont.chi_escatter = tau_cont / abort_dist;
    MacroAtomState mastate{};
    const auto [edist, event_is_boundbound] = get_possible_event_expansion_opacity(
        nonemptymgi, pkt, chi_rpkt_cont, mastate, tau_rnd, abort_dist, nu_cmf_abort, dnu_on_dl, 1.);
    return {edist / abort_dist, (event_is_boundbound && edist <= abort_dist) ? mastate.activatingline : -1};
  };
  const auto finds_line = [&](const double binposition_start, const double binposition_abort, const double tau_rnd,
                              const int lineindex) {
    const auto [distance_ratio, event_lineindex] = find_event(binposition_start, binposition_abort, tau_rnd);
    return event_lineindex == lineindex && (distance_ratio <= 1.) == (lineindex >= 0);
  };

  // the margins of the targets are larger than the change of the Sobolev optical depth along the path
  check(finds_line(first_bin + 0.4, first_bin + 0.8, 0.48, 1), "a partial bin gives the line on the path");
  check(finds_line(first_bin + 0.4, first_bin + 0.8, 0.53, -1), "a partial bin ignores the lines behind the packet");
  check(finds_line(first_bin + 0.4, first_bin + 0.5, 0.01, -1), "a partial bin ignores the lines after the abort");
  check(finds_line(first_bin + 0.7, first_bin + 0.8, 0.01, -1), "a path with no line has no event");

  const double tau_after_complete_bin = 0.5 + bin_tau[first_bin + 1];
  check(finds_line(first_bin + 0.4, first_bin + 2.8, tau_after_complete_bin - 0.05, 2),
        "a complete bin gives an event below the optical depth of the bin");
  check(finds_line(first_bin + 0.4, first_bin + 2.1, tau_after_complete_bin + 0.05, -1),
        "a complete bin gives no event above the optical depth of the bin");
  check(finds_line(first_bin + 0.4, first_bin + 2.8, tau_after_complete_bin + 0.35, 3),
        "the last partial bin keeps the optical depth of the earlier bins");
  check(finds_line(first_bin + 0.4, first_bin + 2.8, tau_after_complete_bin + 0.45, 4),
        "the last partial bin adds the optical depth of a passed line");
  check(finds_line(first_bin + 0.4, first_bin + 2.8, tau_after_complete_bin + 2.45, -1),
        "the last partial bin gives no event above the optical depth of its lines");

  check(finds_line(last_bin + 0.1, last_bin + 6., 0.95, 5), "the last bin of the grid gives its line");
  check(finds_line(last_bin + 0.1, last_bin + 6., 1.05, -1), "a line beyond the last bin of the grid gives no event");

  check(find_event(line_binposition[0], first_bin + 0.4, 0.01, 0., 0).second == 0,
        "a packet on a line interacts with that line");
  check(find_event(line_binposition[0], first_bin + 0.4, 0.01, 0., 1).second == -1,
        "a packet does not interact with its emission line again");

  // the continuum in a bin with no line on the path, and before and after a line
  check_close(find_event(first_bin + 0.7, first_bin + 0.8, 0.2, 0.4).first, 0.5, 1e-9,
              "a continuum event in a partial bin has the correct distance");
  check_close(find_event(first_bin + 0.4, first_bin + 0.8, 0.1, 0.4).first, 0.25, 1e-9,
              "a continuum event before a line has the correct distance");
  check_close(find_event(first_bin + 0.4, first_bin + 0.8, 0.8, 0.4).first, 0.75, 5e-3,
              "a continuum event after a line includes the optical depth of the line");

  // restore the state of the simulation. The assignment needs an empty array.
  {
    const auto test_linelist = std::move(globals::linelist);
  }
  {
    const auto test_expansionopacities = std::move(expansionopacities);
  }
  globals::linelist = std::move(saved_linelist);
  expansionopacities = std::move(saved_expansionopacities);
  globals::cellcache = std::move(saved_cellcache);
  globals::nlines = saved_nlines;
}

// The NLTE solver, the thermal balance, and the cooling list must give the known solution of thermodynamic
// equilibrium. The test starts MPI, because the initialisation of the shared arrays uses MPI barriers.
// The tests leave out these terms:
// - the free-free heating, because it is a Monte Carlo estimator, which is zero before the first propagation;
// - the collisional heating of the thermal balance, because only call_T_e_finder() calculates it, and that
//   function changes T_e. The detailed balance test covers the collisional rates;
// - phi_rate_balance() of ltepop.cc, because it has no collisional recombination
//   (include_collisional_recombination = false), so its ion balance is not the Saha balance;
// - the cooling terms of each process in the cell cache, because only setup_cellcache() of sn3d.cc makes it.
void test_gas_state_in_thermodynamic_equilibrium(int& argc, char**& argv) {
  initialise_mpi(argc, argv);
  globals::setup_mpi_vars();
  {
    const auto repository_data_folder = std::filesystem::absolute("data");
    // unittests must start in the repository root, which holds the data folder
    assert_always(std::filesystem::is_directory(repository_data_folder));
    const TemporaryWorkingFolder gas_state_test_folder{"gasstate"};
    write_gas_state_input_files(repository_data_folder);
    set_log_file("output_0-0.txt");
    initialise_one_cell_simulation();

    // a point of the temperature grid of the rate coefficient tables near 8000 K
    const double T_step_log = (std::log(MAXTEMP) - std::log(MINTEMP)) / (RATECOEFF_TABLESIZE - 1.);
    const auto T_e =
        static_cast<float>(MINTEMP * std::exp(std::round(std::log(8000. / MINTEMP) / T_step_log) * T_step_log));

    constexpr int nonemptymgi = 0;
    set_cell_to_thermodynamic_equilibrium(nonemptymgi, T_e);
    test_saha_boltzmann_populations(nonemptymgi, T_e);
    test_detailed_balance_of_rates(nonemptymgi, T_e);
    test_heating_and_cooling_rates(nonemptymgi);
    test_nlte_solution_is_saha_boltzmann(nonemptymgi);
    test_thermal_emission_at_line_frequencies(nonemptymgi);
    test_decay_energy_after_expansion(nonemptymgi);
    test_decays_in_proper_time();
    test_pellet_decays_in_proper_time(nonemptymgi);
    test_line_search_in_opacity_bins(nonemptymgi);
  }
  MPI_Finalize();
}

}  // anonymous namespace

auto main(int argc, char* argv[]) -> int {
  test_binindex_helpers();
  test_range_chunks();
  test_vector_geometry();
  test_expanding_shell_intersection();
  test_spherical_angle_boundary_intersections();
  if (GRID_TYPE_OVERRIDE.has_value() || FORCE_SPHERICAL_ESCAPE_SURFACE) {
    std::println(
        "The options select a different propagation grid. The tests omit the spherical and cylindrical paths.");
  } else {
    test_spherical_grid_boundary_distance();
    test_spherical_grid_polar_sense();
    test_spherical_grid_grazing_paths();
    test_spherical_grid_paths_near_centre_and_axis();
    test_cylindrical_grid_path_along_z_axis();
  }
  test_escapedirectionbin();
  test_frame_transform();
  test_zero_polarisation_intensity();
  test_meridian();
  test_random_sampling();
  test_item_replaces_sample();
  test_sample_rpkt_emission();
  test_kappagrey_from_Ye();
  test_planck();
  test_nuclide_names();
  test_bateman();
  test_compton();
  test_compton_distribution_independent();
  test_rad_deexcitation();
  test_phixs_table_lookup();
  test_continuum_quantiles_structured_table();
  test_continuum_quantiles_zero_at_table_point();
  test_continuum_quantiles_small_step();
  test_continuum_quantiles_range_below_last_table_point();
  test_continuum_distribution_independent();
  test_closest_transition_randomised();
  test_recombination_rate_rows();
  test_input_helpers();
  test_parse_next_token();
  test_seed64_distinct_states();
  test_ranks_have_distinct_rngstates();
  test_count_groundterm_levels();
  test_calculate_timesteps();
  test_rank_outfile_name();
  test_allranks_outfile_or_cache_name();
  test_gth_solver();
  test_anderson_accelerator();
  test_chargetransfer_helpers();
  test_ionfractions_from_pop_ratios();
  test_nonthermal_solve_upper_triangular();
  // the solver/integrator throw std::domain_error only on precondition violations that this test does not trigger
  // cppcheck-suppress throwInEntryPoint
  test_toms748_and_gauss_kronrod();
  test_simpson_integrator();
#ifdef USE_ZSTD
  {
    const TemporaryWorkingFolder zstd_test_folder{"zstd"};
    test_zstd_input_stream();
    test_zstd_output_stream();
    test_zstd_output_empty_first_flush();
    test_zstd_frame_sequence();
  }
#endif
  test_gas_state_in_thermodynamic_equilibrium(argc, argv);

  std::println("unit tests: {} of {} checks passed", checks_total - checks_failed, checks_total);

  return (checks_failed == 0) ? EXIT_SUCCESS : EXIT_FAILURE;
}
