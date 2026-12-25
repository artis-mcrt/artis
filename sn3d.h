// Small shared helpers for the simulation executables: the lock on the model folder and
// inline numeric utilities (vector sizing, tolerance comparisons, cumulative sampling, and bin-index lookups).

#ifndef SN3D_H
#define SN3D_H

#include <unistd.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <filesystem>
#include <format>
#include <fstream>
#include <ios>
#include <iterator>
#include <print>
#include <string>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>
#pragma clang unsafe_buffer_usage end

#include "mpi_logging.h"
#include "outputfilestream.h"

// A process number identifies a process only on its own host. Other ranks can still run after rank 0 stops.
// Only the owner removes the file. After a crash the user must check the job before removal.
[[nodiscard]] inline auto claim_model_folder() -> std::string {
  std::string owner;
  if (globals::my_rank == 0) {
    std::string host(MPI_MAX_PROCESSOR_NAME, '\0');
    int length = 0;
    assert_always(MPI_Get_processor_name(host.data(), &length) == MPI_SUCCESS);
    host.resize(length);
    owner = std::format("{}\n{}\n{}\n", getpid(), std::filesystem::current_path().generic_string(), host);
    auto pidfile = open_uncompressed_output_file("artis.pid", std::ios::noreplace);
    std::print(pidfile, "{}", owner);
    pidfile.close();
    assert_always(!pidfile.fail());
  }

  // Each rank must wait for the claim before it changes any files.
  MPI_Barrier_allranks();
  return owner;
}

inline void finalise_mpi_and_release_model_folder(const std::string& owner) {
  MPI_Barrier_allranks();
  MPI_Finalize();
  if (globals::my_rank == 0) {
    // An input check changes the current folder. Only the plain file in the model folder can hold this lock.
    const auto filename = globals::path_to_modelfolder + "artis.pid";
    assert_always(std::filesystem::is_regular_file(std::filesystem::symlink_status(filename)));
    auto pidfile = std::ifstream(filename);
    std::string current_owner(owner.size(), '\0');
    if (!pidfile.read(current_owner.data(), static_cast<std::streamsize>(current_owner.size())) ||
        current_owner != owner || pidfile.peek() != std::char_traits<char>::eof()) {
      fatal_crash("The file '{}' changed. This job cannot remove it.", filename);
    }
    assert_always(std::filesystem::remove(filename));
  }
}

template <typename T>
constexpr void reserve_resize(std::vector<T>& vec, const size_t size) {
  // just resizing can (only with libstdc++?) allocate a larger capacity than needed
  vec.reserve(size);
  vec.resize(size);
}

template <double fractional_accuracy>
inline auto ftol(const double a, const double b) -> bool {
  return std::abs(a - b) <= (fractional_accuracy * std::min(std::abs(a), std::abs(b)));
}

// Return the first index whose array value is strictly greater than target.
// Using upper_bound consistently prevents zero-weight entries from being selected when
// target is exactly equal to a repeated cumulative value.
template <typename Range, typename Value>
[[nodiscard]] constexpr auto index_upperbound(const Range& cumulative_values, const Value& target) -> ptrdiff_t {
  return std::ranges::upper_bound(cumulative_values, target) - std::begin(cumulative_values);
}

template <typename Range, typename Value>
[[nodiscard]] constexpr auto int_index_upperbound(const Range& cumulative_values, const Value& target) -> int {
  return static_cast<int>(index_upperbound(cumulative_values, target));
}

// Return the first index whose array value is greater than or equal to target.
template <typename Range, typename Value>
[[nodiscard]] constexpr auto index_lowerbound(const Range& cumulative_values, const Value& target) -> ptrdiff_t {
  return std::ranges::lower_bound(cumulative_values, target) - std::begin(cumulative_values);
}

template <typename Range, typename Value>
[[nodiscard]] constexpr auto int_index_lowerbound(const Range& cumulative_values, const Value& target) -> int {
  return static_cast<int>(index_lowerbound(cumulative_values, target));
}

static_assert(index_upperbound(std::array{1., 2., 2., 3.}, 2.) == 3);  // skips over repeated (zero-weight) entries
static_assert(index_upperbound(std::array{1., 2., 2., 3.}, 0.5) == 0);
static_assert(index_upperbound(std::array{1., 2., 2., 3.}, 3.) == 4);  // target >= all values gives the past-end index
static_assert(index_lowerbound(std::array{1., 2., 2., 3.}, 2.) == 1);
static_assert(index_lowerbound(std::array{1., 2., 2., 3.}, 4.) == 4);

// Signed bin index of value on a grid spaced uniformly by binwidth, where bin 0 starts at minvalue.
// Values below minvalue give negative indices and values past the last bin give indices >= nbins, so
// the caller must range-check the result. Flooring matters here: a plain int cast would truncate toward
// zero and misplace values up to one bin width below minvalue into bin 0.
[[nodiscard]] constexpr auto get_linearbinindex(const double value, const double minvalue, const double binwidth)
    -> ptrdiff_t {
  const double fracindex = (value - minvalue) / binwidth;
  // floor implemented with constexpr-legal operations (std::floor is not constant-evaluable on all
  // of the supported standard libraries yet)
  const auto truncated = static_cast<ptrdiff_t>(fracindex);
  return (fracindex < static_cast<double>(truncated)) ? truncated - 1 : truncated;
}

static_assert(get_linearbinindex(1.5, 1., 1.) == 0);
static_assert(get_linearbinindex(3., 1., 1.) == 2);
static_assert(get_linearbinindex(1., 1., 1.) == 0);  // bins are left-closed
static_assert(get_linearbinindex(0.5, 1., 1.) == -1);  // below the grid must not land in bin 0
static_assert(get_linearbinindex(-5., 1., 2.) == -3);

// Bin index of value on a grid of nbins bins spaced uniformly in the log of the value, where bin 0
// starts at minvalue and each bin spans dlog in log space. The caller must ensure that value is within
// the grid range (minvalue < value < maximum); the clamp only guards against floating-point rounding
// placing an in-range value just outside [0, nbins-1].
[[nodiscard]] inline auto get_logbinindex(const double value, const double minvalue, const double dlog,
                                          const ptrdiff_t nbins) -> ptrdiff_t {
  return std::clamp(static_cast<ptrdiff_t>(std::floor((std::log(value) - std::log(minvalue)) / dlog)), 0Z, nbins - 1);
}

// Edge value of a log-uniformly spaced grid whose bin 0 starts at minvalue with logarithmic spacing
// dlog, i.e. bin i spans [get_loggrid_edge(minvalue, dlog, i), get_loggrid_edge(minvalue, dlog, i + 1)).
// Inverse of get_logbinindex().
[[nodiscard]] inline auto get_loggrid_edge(const double minvalue, const double dlog, const double index) -> double {
  return std::exp(std::log(minvalue) + (index * dlog));
}

#endif  // SN3D_H
