// The start of MPI, the log file of each rank, the build information, and the reports of warnings and fatal errors.

#include "mpi_logging.h"

#include <array>
#include <chrono>
#include <cstdarg>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <format>
#include <iostream>
#include <print>
#include <sstream>
#include <string>
#include <string_view>
#include <thread>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>
#pragma clang unsafe_buffer_usage end

#include "constants.h"
#include "outputfilestream.h"
#include "version.h"

namespace {

// GCC counts the definition of a variable with a constructor as a use, so the threadprivate pragma must come
// between this declaration and the definition below.
extern OutputFileStream output_file;
bool outputstartofline = true;

#if defined(_OPENMP) && !defined(GPU_ON)
#pragma omp threadprivate(output_file, outputstartofline)
#endif

OutputFileStream output_file;
std::thread::id mpi_main_thread;
// the log messages of this rank with the tag [warning], in all threads
ALIGNAS_AVOID_FALSE_SHARING std::int64_t warning_message_count = 0;

// Only the main thread can call MPI with MPI_THREAD_FUNNELED. Test its identity before any MPI call.
[[noreturn]] void abort_run() noexcept {
  if (std::this_thread::get_id() == mpi_main_thread) {
    int mpi_initialized = 0;
    MPI_Initialized(&mpi_initialized);
    int mpi_finalized = 0;
    MPI_Finalized(&mpi_finalized);
    if (mpi_initialized != 0 && mpi_finalized == 0) {
      MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
    }
  }
  std::abort();
}

// Prepend an ISO-8601 timestamp when starting a new output line.
void print_line_start() noexcept {
  if (outputstartofline) {
    std::print(output_file, "{:%FT%TZ} ", std::chrono::floor<std::chrono::seconds>(std::chrono::system_clock::now()));
  }
}
}  // anonymous namespace

void initialise_mpi(int& argc, char**& argv) {
  mpi_main_thread = std::this_thread::get_id();
  int provided = MPI_THREAD_SINGLE;
  // OpenMP, standard parallelism, and zstd can create threads. Only the main thread calls MPI.
  const int result = MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &provided);
  if (result != MPI_SUCCESS) {
    fatal_crash("MPI_Init_thread failed with error {}", result);
  }
  if (provided < MPI_THREAD_FUNNELED) {
    fatal_crash("MPI provides thread level {}, but ARTIS needs MPI_THREAD_FUNNELED ({})", provided,
                static_cast<int>(MPI_THREAD_FUNNELED));
  }
}

// the logs stay plain, so tail -f and the job scripts read them. exspec-after.sh compresses them later.
void set_log_file(const std::string_view filename) noexcept { output_file = open_uncompressed_output_file(filename); }

void print_build_version() {
  std::println("git version: {}", GIT_VERSION);
  std::println("git branch: {}", GIT_BRANCH);
  std::println("preset: {}", ARTISOPTIONS_SYMLINK_TARGET);
  std::println("compiler: {}", COMPILER_VERSION_LINE);
}

void log_git_metadata_and_artisoptions() {
  printlnlog("git branch: {}", GIT_BRANCH);
  printlnlog("git version: {}", GIT_VERSION);
  printlnlog("git status: {}", GIT_STATUS);
  printlnlog("preset: {}", ARTISOPTIONS_SYMLINK_TARGET);
  std::istringstream uncommitted_preset_edit_lines{std::string{UNCOMMITTED_PRESET_EDITS}};
  for (std::string edit_line; std::getline(uncommitted_preset_edit_lines, edit_line);) {
    printlnlog("uncommitted preset edits: {}", edit_line);
  }
  printlnlog("compiler: {}", COMPILER_VERSION_LINE);
  printlnlog("compile flags: {}", COMPILE_FLAGS);
  std::array<char, MPI_MAX_LIBRARY_VERSION_STRING> mpi_library_version{};
  int mpi_library_version_length = 0;
  MPI_Get_library_version(mpi_library_version.data(), &mpi_library_version_length);
  // Open MPI includes the null character in the length, so the text ends at the null character
  const std::string_view mpi_library_version_text{mpi_library_version.data()};
  // some MPI libraries give several lines
  printlnlog("MPI library: {}", mpi_library_version_text.substr(0, mpi_library_version_text.find('\n')));
  std::istringstream option_lines{std::string{ARTISOPTIONS_LINES}};
  for (std::string option_line; std::getline(option_lines, option_line);) {
    if (!option_line.empty()) {
      printlnlog("artisoptions.h: {}", option_line);
    }
  }
}

void log_write(const std::string_view message, const bool add_newline) noexcept {
  if (message.contains("[warning]")) {
    atomicadd(warning_message_count, 1);
  }
  print_line_start();
  if (add_newline) {
    std::println(output_file, "{}", message);
    outputstartofline = true;
  } else {
    std::print(output_file, "{}", message);
    if (!message.empty()) {
      outputstartofline = (message.back() == '\n');
    }
  }
  output_file.flush();
}

auto get_warning_message_count_of_all_ranks() -> std::int64_t {
  auto warning_message_count_of_all_ranks = atomicload(warning_message_count);
  MPI_Allreduce_safe(warning_message_count_of_all_ranks, MPI_SUM, MPI_COMM_WORLD);
  return warning_message_count_of_all_ranks;
}

DEVICE_FUNC void report_assert_failure(const char* file, const int line, const char* expr, const char* func) noexcept {
  MY_IF_DEVICE(
      printf("\n[rank %d] %s:%d: failed assertion `%s` in function %s\n", globals::my_rank, file, line, expr, func););
  MY_IF_HOST(if (output_file) {
    std::println(output_file, "\n[rank {}] {}:{}: failed assertion `{}` in function {}", globals::my_rank, file, line,
                 expr, func);
    output_file.flush();
  } std::println(std::cerr, "\n[rank {}] {}:{}: failed assertion `{}` in function {}", globals::my_rank, file, line,
                 expr, func);
             abort_run(););
}

void report_fatal_error_and_abort(const char* file, const int line, const char* func, const char* message) noexcept {
  if (output_file) {
    std::println(output_file, "\n[rank {}] [error] {}:{} in {}: {}", globals::my_rank, file, line, func, message);
    output_file.flush();
  }
  std::println(std::cerr, "\n[rank {}] [error] {}:{} in {}: {}", globals::my_rank, file, line, func, message);
  abort_run();
}

void set_terminate_handler_to_fatal_error() noexcept {
  std::set_terminate([] {
    // a failure inside this handler must end the run and not call the handler again
    std::set_terminate(abort_run);
    std::string message = "std::terminate() stopped the run";
    try {
      if (const auto exception = std::current_exception()) {
        std::rethrow_exception(exception);
      }
    } catch (const std::exception& error) {
      message += std::format(" after an uncaught exception: {}", error.what());
    } catch (...) {
      message += " after an uncaught exception that is not a std::exception";
    }
    report_fatal_error_and_abort(__FILE__, __LINE__, "the terminate handler", message.c_str());
  });
}
