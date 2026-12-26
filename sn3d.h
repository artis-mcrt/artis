// Small shared helpers for the simulation executables: the lock of the model folder and
// inline numeric utilities (vector sizing, tolerance comparisons, cumulative sampling, and bin-index lookups).

#ifndef SN3D_H
#define SN3D_H

#include <sys/types.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <cerrno>
#include <cmath>
#include <csignal>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <ios>
#include <iterator>
#include <ostream>
#include <print>
#include <string>
#include <system_error>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>
#pragma clang unsafe_buffer_usage end

#include "mpi_logging.h"

// The process that owns the model folder. The lock file artis.pid holds these values, one on each line.
struct ModelFolderOwner {
  pid_t pid{0};
  std::string model_folder;
  std::string host;
  std::string slurm_job_id;

  [[nodiscard]] auto operator==(const ModelFolderOwner&) const -> bool = default;
};

// an absent or incomplete lock file gives empty values
[[nodiscard]] inline auto read_model_folder_owner() -> ModelFolderOwner {
  ModelFolderOwner owner;
  std::ifstream lockfile("artis.pid");
  lockfile >> owner.pid >> std::ws;
  std::getline(lockfile, owner.model_folder);
  std::getline(lockfile, owner.host);
  std::getline(lockfile, owner.slurm_job_id);
  return owner;
}

// A process number identifies a process only on its own host. The job scripts test the Slurm job of a lock from
// another host (see scripts/remove-old-model-folder-lock.sh).
[[nodiscard]] inline auto is_owner_known_to_have_ended(const ModelFolderOwner& owner, const ModelFolderOwner& this_job)
    -> bool {
  if (owner.pid <= 0 || owner.host != this_job.host) {
    return false;
  }
  // a copy of a model folder can have the lock file of the original folder
  return owner.model_folder != this_job.model_folder || owner.pid == this_job.pid ||
         (kill(owner.pid, 0) != 0 && errno == ESRCH);
}

// Create the lock file, so that no other job changes the files of the model folder. An existing lock stops the run.
[[nodiscard]] inline auto claim_model_folder() -> ModelFolderOwner {
  ModelFolderOwner this_job;
  if (globals::my_rank == 0) {
    std::array<char, MPI_MAX_PROCESSOR_NAME> host{};
    int host_length = 0;
    MPI_Get_processor_name(host.data(), &host_length);
    const auto* const slurm_job_id = std::getenv("SLURM_JOB_ID");  // NOLINT(concurrency-mt-unsafe)
    this_job = {
        .pid = getpid(),
        .model_folder = std::filesystem::current_path().generic_string(),
        .host = host.data(),
        .slurm_job_id = (slurm_job_id != nullptr) ? slurm_job_id : "none",
    };

    if (is_owner_known_to_have_ended(read_model_folder_owner(), this_job)) {
      // Only the job that makes this folder can remove an old lock. Without it, a second job could test the old lock
      // and then remove the new lock of the first job.
      if (!std::filesystem::create_directory("artis.pid.removal")) {
        fatal_crash(
            "The folder artis.pid.removal says that another job removes an old lock file artis.pid now. If no other "
            "job runs, remove the folder and start again.");
      }
      if (is_owner_known_to_have_ended(read_model_folder_owner(), this_job)) {
        std::println(stderr, "[warning] artis.pid is the lock of a process that ended. This job replaces the lock.");
        std::filesystem::remove("artis.pid");
      }
      std::filesystem::remove("artis.pid.removal");
    }

    // noreplace makes the test for an existing file and the creation one operation, also on a network file system
    std::ofstream lockfile("artis.pid", std::ios::noreplace);
    if (!lockfile) {
      if (!std::filesystem::exists("artis.pid")) {
        fatal_crash("Could not create the lock file artis.pid in the model folder.");
      }
      const auto owner = read_model_folder_owner();
      fatal_crash(
          "The lock file artis.pid says that another job uses this model folder: process {} on the host '{}', Slurm "
          "job '{}', folder '{}'. If that job does not run, remove artis.pid and start again.",
          owner.pid, owner.host, owner.slurm_job_id, owner.model_folder);
    }
    std::println(lockfile, "{}\n{}\n{}\n{}", this_job.pid, this_job.model_folder, this_job.host, this_job.slurm_job_id);
    lockfile.close();
    assert_always(!lockfile.fail());
  }

  // no rank changes a file before rank 0 has the lock
  MPI_Barrier_allranks();
  return this_job;
}

// Remove the lock file after the last write of each rank
inline void release_model_folder(const ModelFolderOwner& this_job) {
  MPI_Barrier_allranks();
  if (globals::my_rank == 0) {
    // the output is complete, so a lost lock gives only a warning
    if (read_model_folder_owner() != this_job) {
      std::println(stderr,
                   "[warning] artis.pid was removed or changed during this job. Check that no other job used the model "
                   "folder at the same time.");
      return;
    }
    std::error_code ec;
    std::filesystem::remove("artis.pid", ec);
    if (ec) {
      std::println(stderr, "[warning] could not remove artis.pid: {}", ec.message());
    }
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
