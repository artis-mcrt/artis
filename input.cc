// This file reads the main input files: the atomic dataset (adata.txt, compositiondata.txt, transitiondata.txt,
// phixsdata_v2.txt) and the run-time parameters (input.toml). It also sets up the simulation timesteps.

#include "input.h"

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <format>
#include <functional>
#include <istream>
#include <iterator>
#include <limits>
#include <optional>
#include <print>
#include <ranges>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <system_error>
#include <tuple>
#include <type_traits>
#include <utility>
#include <variant>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>
#pragma clang unsafe_buffer_usage end

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "decay.h"
#include "globals.h"
#include "inputfilestream.h"
#include "kpkt.h"
#include "mpi_logging.h"
#include "outputfilestream.h"
#include "packet.h"
#include "random.h"
#include "ratecoeff.h"
#include "sn3d.h"

namespace {

// level index of the ground state in the input files (0 or 1), autodetected from the first level in adata.txt
int groundstate_index_in = -1;

// first value in this array is not used but exists so the indexes match those of the phixsdata_filenames array
std::array<bool, 3> phixs_file_version_exists;

const std::array phixsdata_filenames{"IGNORE", "phixsdata.txt", "phixsdata_v2.txt"};

// the memory of the ion spans of globals::elements
MPI_shared_array<Ion> allions;

// Used when USE_LUT_PHOTOION or USE_ION_BFHEATING_ESTIMATORS is enabled
MPI_shared_array<int> groundcont_element{};
MPI_shared_array<int> groundcont_ion{};

struct TempEnergyLevel {
  double epsilon{-1};  // Excitation energy of this level relative to the neutral ground level.
  int alltrans_startdown{};  // index into globals::alltrans for first down transition from this level
  int ndowntrans{0};  // Number of down transitions from this level
  int nuptrans{0};  // Number of up transitions from this level
  float stat_weight{0.};  // statistical weight of this level

  [[nodiscard]] constexpr auto alltrans_startup() const -> int {
    // index into globals::alltrans for first up transition from this level
    return alltrans_startdown + ndowntrans;
  }
};

struct IonTransitionsInput {
  int lower;
  int upper;
  float A;
  float coll_str;
  bool forbidden;
};

struct TempAllTransInput {
  int targetlevelindex;
  float einstein_A;
  float coll_str;
  float osc_strength;
  bool forbidden;
};

// only used temporarily during input before copy to node-shared globals::allphixstargets_levelindex and
// allphixstargets_probability
struct PhotoionTarget {
  double probability;  // fraction of phixs cross section leading to this final level
  int levelindex;  // index of upper ion level after photoionisation
};

// temporary for reading before sorting and copy to globals::linelist structure of arrays
struct TempLineTransitionInput {
  double nu;
  float einstein_A;
  int elementindex;
  int ionindex;
  int upperlevelindex;
  int lowerlevelindex;
};

// one row of autoion.txt for an included ion, with the level numbers of the file
struct AutoionTransitionInput {
  int element;
  int lowerion;
  int upperion;
  int lowerlevel_in;
  int upperlevel_in;
  double autoion_A;
};

// mutable views of the per-level photoionisation arrays while read_phixs_data() builds them, before
// they are published into the read-only members of globals::alllevels
struct PhixsLevelBuilders {
  std::span<int> phixsstart;
  std::span<int> nphixstargets;
  std::span<int> phixstargetstart;
};

// the values of input.toml
struct InputParameters {
  std::int64_t random_seed{};
  int num_timesteps{};
  int timestep_start{};
  int timestep_finish{};
  double time_start_days{};
  double time_end_days{};
  bool continue_from_saved{};
  int num_lte_timesteps{};
  int num_grey_timesteps{};
  double grey_optical_depth_threshold{};
  int num_packet_files{};
};

struct InputParameterKey {
  std::string_view key;
  std::variant<std::int64_t InputParameters::*, int InputParameters::*, double InputParameters::*,
               bool InputParameters::*>
      member;
};

// the keys of input.toml. The file must give each key one time.
constexpr auto input_parameter_keys = std::to_array<InputParameterKey>({
    {.key = "random_seed", .member = &InputParameters::random_seed},
    {.key = "num_timesteps", .member = &InputParameters::num_timesteps},
    {.key = "timestep_start", .member = &InputParameters::timestep_start},
    {.key = "timestep_finish", .member = &InputParameters::timestep_finish},
    {.key = "time_start_days", .member = &InputParameters::time_start_days},
    {.key = "time_end_days", .member = &InputParameters::time_end_days},
    {.key = "continue_from_saved", .member = &InputParameters::continue_from_saved},
    {.key = "num_lte_timesteps", .member = &InputParameters::num_lte_timesteps},
    {.key = "num_grey_timesteps", .member = &InputParameters::num_grey_timesteps},
    {.key = "grey_optical_depth_threshold", .member = &InputParameters::grey_optical_depth_threshold},
    {.key = "num_packet_files", .member = &InputParameters::num_packet_files},
});

// the form of a value of input.toml, for the message of an unreadable value
template <typename T>
[[nodiscard]] constexpr auto get_toml_value_form() -> std::string_view {
  if constexpr (std::same_as<T, bool>) {
    return "true or false";
  }
  if constexpr (std::floating_point<T>) {
    return "a number of TOML with no plus sign in front, e.g. 3, 0.5, or 1e-6, and not 3. or +1";
  }
  return "an integer of TOML with no plus sign in front, e.g. 8, and not 008, 8.0, or +8";
}

// The key of a line of input.toml, or an empty text for a line without an equals sign before its comment.
[[nodiscard]] constexpr auto get_input_parameter_key(const std::string_view line) -> std::string_view {
  const auto line_without_comment = line.substr(0, line.find('#'));
  const auto equals_position = line_without_comment.find('=');
  return equals_position == std::string_view::npos
             ? std::string_view{}
             : trim_token_whitespace(line_without_comment.substr(0, equals_position));
}
static_assert(get_input_parameter_key("timestep_start = 0   # the first timestep") == "timestep_start");
static_assert(get_input_parameter_key("# num_timesteps = 10").empty());
static_assert(get_input_parameter_key("\tnum_timesteps=10#c") == "num_timesteps");
static_assert(get_input_parameter_key("num_timesteps 10  # the value needs an = sign").empty());
static_assert(get_input_parameter_key("= 10").empty() && get_input_parameter_key("").empty());

// Read input.toml. Each line that is not blank and not a comment is `key = value`, and a # starts a comment. The
// value is true or false, an integer, or a float. The file holds only printable ASCII characters and tabs. These rules
// are a subset of TOML, so a TOML library can also read the file. Each of these stops the run:
// - a character that the file must not hold;
// - an unknown key;
// - a second line for a key;
// - an absent key;
// - an unreadable value.
auto read_input_parameters(const std::string_view filename) -> InputParameters {
  InputParameters parameters;
  std::array<bool, input_parameter_keys.size()> key_was_read{};
  auto file = istream_required(filename);
  std::string line;
  for (int line_number = 1; std::getline(file, line); line_number++) {
    const bool line_ended_with_line_feed = !file.eof();
    if (line_ended_with_line_feed && line.ends_with('\r')) {
      line.pop_back();
    }
    for (const char character : line) {
      const auto byte = static_cast<unsigned char>(character);
      if ((byte < 0x20 && byte != '\t') || byte >= 0x7F) {
        fatal_crash("{} has the byte 0x{:02X} in line {}, but it must hold only printable ASCII characters and tabs",
                    filename, static_cast<int>(byte), line_number);
      }
    }
    if (lineiscommentonly(line)) {
      continue;
    }
    const auto key = get_input_parameter_key(line);
    if (key.empty()) {
      fatal_crash("{} has the line '{}', but each line must be 'key = value'", filename, line);
    }
    const auto key_index = static_cast<size_t>(std::ranges::distance(
        input_parameter_keys.begin(), std::ranges::find(input_parameter_keys, key, &InputParameterKey::key)));
    if (key_index == input_parameter_keys.size()) {
      fatal_crash("{} has the unknown key '{}'. scripts/input-template.toml shows the keys", filename, key);
    }
    if (key_was_read[key_index]) {
      fatal_crash("{} gives the key '{}' on two lines", filename, key);
    }
    key_was_read[key_index] = true;

    const auto line_without_comment = std::string_view{line}.substr(0, line.find('#'));
    const auto value_text = trim_token_whitespace(line_without_comment.substr(line_without_comment.find('=') + 1));
    std::visit(
        [&](const auto member) {
          auto& value = parameters.*member;
          if (!parse_toml_value(value_text, value)) {
            fatal_crash("{} gives {} = '{}', but the value must be {}", filename, key, value_text,
                        get_toml_value_form<std::remove_cvref_t<decltype(value)>>());
          }
        },
        input_parameter_keys[key_index].member);
  }
  for (size_t key_index = 0; key_index < input_parameter_keys.size(); key_index++) {
    if (!key_was_read[key_index]) {
      fatal_crash("{} has no line for the key '{}'. scripts/input-template.toml shows the keys", filename,
                  input_parameter_keys[key_index].key);
    }
  }
  return parameters;
}

// Stop the run if the timestep range of input.toml is not valid.
void check_timestep_range(const std::string_view filename, const int ntimesteps, const int timestep_start,
                          const int timestep_finish) {
  if (timestep_start < 0 || timestep_start >= ntimesteps || timestep_start > timestep_finish ||
      timestep_finish > ntimesteps) {
    fatal_crash(
        "{} gives timestep_start {} and timestep_finish {}, but they must obey 0 <= timestep_start < "
        "num_timesteps = {} and timestep_start <= timestep_finish <= num_timesteps",
        filename, timestep_start, timestep_finish, ntimesteps);
  }
}

void read_phixs_data_table(std::istream& phixsfile, const int nphixspoints_inputtable, const int element,
                           const int lowerion, const int lowerlevel, const int upperion, int upperlevel_in,
                           std::vector<float>& tmpallphixs, std::vector<PhotoionTarget>& tmpallphixstargets,
                           size_t* mem_usage_phixs, const int phixs_file_version, const int phixs_groundstate_index_in,
                           const PhixsLevelBuilders& levelbuilders) {
  std::string phixsline;
  const auto phixstargetstart = static_cast<int>(tmpallphixstargets.size());
  const auto lowerionlower_uniquelevelindex = get_uniquelevelindex(element, lowerion, lowerlevel);
  const auto* const phixs_filename = phixsdata_filenames[phixs_file_version];
  const int atomic_number = get_atomicnumber(element);
  const int lower_ionstage = get_ionstage(element, lowerion);
  if (levelbuilders.phixstargetstart[lowerionlower_uniquelevelindex] != -1 &&
      levelbuilders.phixstargetstart[lowerionlower_uniquelevelindex] != phixstargetstart) {
    fatal_crash("Z={} ionstage {} level {} has two photoionisation tables in the phixsdata files",
                get_atomicnumber(element), get_ionstage(element, lowerion), lowerlevel);
  }
  levelbuilders.phixstargetstart[lowerionlower_uniquelevelindex] = phixstargetstart;
  if (upperlevel_in >= 0) {  // file gives photoionisation to a single target state only
    int upperlevel = upperlevel_in - phixs_groundstate_index_in;
    if (upperlevel < 0) {
      fatal_crash("{}: Z={} ionstage {} level {} has a target level number below the first level number {}",
                  phixs_filename, atomic_number, lower_ionstage, lowerlevel, phixs_groundstate_index_in);
    }
    assert_always(levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] == 0 ||
                  levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] == 1);
    levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] = 1;

    if (SINGLE_LEVEL_TOP_ION && (upperion == get_nions(element) - 1)) {
      // top ion has only one level, so send it to that level
      upperlevel = 0;
    }

    tmpallphixstargets.push_back({.probability = 1., .levelindex = upperlevel});
  } else {  // upperlevel < 0, indicating that a table of upper levels and their probabilities will follow
    int in_nphixstargets = 0;
    if (!get_noncommentline(phixsfile, phixsline)) {
      fatal_crash("{} ends before the target count of Z={} ionstage {} level {}", phixs_filename, atomic_number,
                  lower_ionstage, lowerlevel);
    }
    if (!(std::stringstream(phixsline) >> in_nphixstargets) || in_nphixstargets <= 0) {
      fatal_crash("{}: Z={} ionstage {} level {} has the line '{}', but the target count must be a positive integer",
                  phixs_filename, atomic_number, lower_ionstage, lowerlevel, phixsline);
    }
    // read in a table of target states and probabilities and store them
    if (!SINGLE_LEVEL_TOP_ION || upperion < get_nions(element) - 1)  // in case the top ion has nlevelsmax = 1
    {
      assert_always(levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] == 0 ||
                    levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] == in_nphixstargets);
      levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] = in_nphixstargets;

      double probability_sum = 0.;
      for (int i = 0; i < in_nphixstargets; i++) {
        double phixstargetprobability{NAN};
        if (!get_noncommentline(phixsfile, phixsline)) {
          fatal_crash("{} ends after {} of the {} targets of Z={} ionstage {} level {}", phixs_filename, i,
                      in_nphixstargets, atomic_number, lower_ionstage, lowerlevel);
        }
        if (!(std::stringstream(phixsline) >> upperlevel_in >> phixstargetprobability) ||
            !(phixstargetprobability > 0)) {
          fatal_crash(
              "{}: Z={} ionstage {} level {} has the target line '{}', but it must give a level and a positive "
              "probability",
              phixs_filename, atomic_number, lower_ionstage, lowerlevel, phixsline);
        }
        const int upperlevel = upperlevel_in - phixs_groundstate_index_in;
        tmpallphixstargets.push_back({.probability = phixstargetprobability, .levelindex = upperlevel});

        probability_sum += phixstargetprobability;
      }

      // the file must give each target level only once. A repeated target level makes two continua that differ
      // only in their probabilities. It also hides an error in the atomic data
      for (int i = 0; i < in_nphixstargets; i++) {
        for (int j = i + 1; j < in_nphixstargets; j++) {
          if (tmpallphixstargets[phixstargetstart + i].levelindex ==
              tmpallphixstargets[phixstargetstart + j].levelindex) {
            fatal_crash(
                "{}: Z={} ionstage {} level {}: the photoionisation table gives the level {} as target {} "
                "and also as target {}. Each target level must occur only once",
                phixsdata_filenames[phixs_file_version], get_atomicnumber(element), get_ionstage(element, lowerion),
                lowerlevel, tmpallphixstargets[phixstargetstart + i].levelindex, i, j);
          }
        }
      }

      if (fabs(probability_sum - 1.0) > 0.01) {
        fatal_crash(
            "photoionisation table for Z={} ionstage {} level {} has target probabilities that sum to "
            "{:g} (expected 1.0 +/- 0.01)",
            get_atomicnumber(element), get_ionstage(element, lowerion), lowerlevel, probability_sum);
      }
    } else {  // file has table of target states and probabilities but our top ion is limited to one level
      levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] = 1;

      for (int i = 0; i < in_nphixstargets; i++) {
        if (!get_noncommentline(phixsfile, phixsline)) {
          fatal_crash("{} ends after {} of the {} targets of Z={} ionstage {} level {}", phixs_filename, i,
                      in_nphixstargets, atomic_number, lower_ionstage, lowerlevel);
        }
      }

      // send it to the ground state of the top ion
      tmpallphixstargets.push_back({.probability = 1., .levelindex = 0});
    }
  }

  // a target level outside the levels kept from compositiondata.txt would index the level block of another ion
  for (const auto& phixstarget : std::span{tmpallphixstargets}.subspan(phixstargetstart)) {
    if (phixstarget.levelindex < 0 || phixstarget.levelindex >= get_nlevels(element, upperion)) {
      fatal_crash(
          "Z={} ionstage {} level {} photoionises to level {} of ionstage {}, but compositiondata.txt keeps only {} "
          "levels of that ion",
          get_atomicnumber(element), get_ionstage(element, lowerion), lowerlevel, phixstarget.levelindex,
          get_ionstage(element, upperion), get_nlevels(element, upperion));
    }
  }

  assert_always(tmpallphixs.size() % globals::NPHIXSPOINTS == 0);
  const auto tmpphixsstart = tmpallphixs.size();
  levelbuilders.phixsstart[lowerionlower_uniquelevelindex] = static_cast<int>(tmpphixsstart / globals::NPHIXSPOINTS);
  tmpallphixs.resize(tmpallphixs.size() + globals::NPHIXSPOINTS);

  const auto levelphixstable = std::span{tmpallphixs}.subspan(tmpphixsstart, globals::NPHIXSPOINTS);
  if (phixs_file_version == 1) {
    if (levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] != 1 ||
        tmpallphixstargets[levelbuilders.phixstargetstart[lowerionlower_uniquelevelindex]].levelindex != 0) {
      fatal_crash(
          "phixsdata.txt: Z={} ionstage {} level {} has a target other than the ground state of the upper ion. This "
          "file format permits only the ground state as the target",
          atomic_number, lower_ionstage, lowerlevel);
    }

    const double nu_edge = (epsilon(element, upperion, 0) - epsilon(element, lowerion, lowerlevel)) / H;

    auto nugrid_in = std::vector<double>(nphixspoints_inputtable);
    auto phixs_in = std::vector<double>(nphixspoints_inputtable);

    for (int i = 0; i < nphixspoints_inputtable; i++) {
      double energy = -1.;
      double phixs = -1.;
      if (!get_noncommentline(phixsfile, phixsline)) {
        fatal_crash("phixsdata.txt ends after {} of the {} points of the table of Z={} ionstage {} level {}", i,
                    nphixspoints_inputtable, atomic_number, lower_ionstage, lowerlevel);
      }
      if (!(std::stringstream(phixsline) >> energy >> phixs) || !(energy >= 0) || !(phixs >= 0)) {
        fatal_crash(
            "phixsdata.txt: the table of Z={} ionstage {} level {} has the line '{}', but each line must give an "
            "energy and a cross-section that are zero or positive",
            atomic_number, lower_ionstage, lowerlevel, phixsline);
      }
      nugrid_in[i] = nu_edge + ((energy * 13.6 * EV) / H);
      // the interpolation below searches the energies, so they must increase
      if (i > 0 && !(nugrid_in[i] > nugrid_in[i - 1])) {
        fatal_crash(
            "phixsdata.txt: the table of Z={} ionstage {} level {} has the line '{}', but its energy must be above "
            "the energy of the line before it",
            atomic_number, lower_ionstage, lowerlevel, phixsline);
      }
      // the photoionisation cross-sections in the database are given in Mbarn=1e6 * 1e-28m^2
      // to convert to cgs units multiply by 1e-18
      phixs_in[i] = phixs * 1e-18;
    }
    const double nu_max = nugrid_in.back();

    // Now interpolate these cross-sections
    levelphixstable[0] = static_cast<float>(phixs_in[0]);

    for (int i = 1; i < globals::NPHIXSPOINTS; i++) {
      const double nu = nu_edge * (1. + (i * globals::NPHIXSNUINCREMENT));
      if (nu >= nu_max) {
        levelphixstable[i] = static_cast<float>(phixs_in[nphixspoints_inputtable - 1] * pow3(nu_max / nu));
      } else {
        if (nu < nugrid_in[0]) {
          fatal_crash(
              "phixsdata.txt: the table of Z={} ionstage {} level {} starts {:g} Ry above the ionisation threshold "
              "{:g} eV of the level. The table must start at the threshold with the energy 0. adata.txt must give "
              "the level an energy below the ground level of the upper ion",
              atomic_number, lower_ionstage, lowerlevel, (nugrid_in[0] - nu_edge) * H / (13.6 * EV), nu_edge * H / EV);
        }
        const auto index_above =
            static_cast<std::ptrdiff_t>(std::ranges::upper_bound(nugrid_in, nu) - nugrid_in.begin());
        assert_always(index_above < nphixspoints_inputtable);
        const auto index_below = index_above - 1;
        assert_always(index_below >= 0);
        const auto phixs_interp = static_cast<float>(
            std::lerp(phixs_in[index_below], phixs_in[index_above],
                      (nu - nugrid_in[index_below]) / (nugrid_in[index_above] - nugrid_in[index_below])));
        levelphixstable[i] = phixs_interp;
      }
    }
  } else {
    for (int i = 0; i < globals::NPHIXSPOINTS; i++) {
      float phixs{NAN};
      if (!(phixsfile >> phixs) || !(phixs >= 0)) {
        fatal_crash(
            "phixsdata_v2.txt: the table of Z={} ionstage {} level {} ends or has an unreadable or negative value at "
            "point {} of {}",
            atomic_number, lower_ionstage, lowerlevel, i, globals::NPHIXSPOINTS);
      }

      // the photoionisation cross-sections in the database are given in Mbarn = 1e6 * 1e-28m^2
      // to convert to cgs units multiply by 1e-18
      levelphixstable[i] = static_cast<float>(phixs * 1e-18);
    }
  }

  // Every photoionisation target of this level is a level that the upper ion can recombine from, so raise the
  // upper ion's maxrecombininglevel to cover them. The topmost included ion is skipped because it has no ion
  // above it to recombine into.
  if (lowerion < get_nions(element) - 1) {
    for (int phixstargetindex = 0; phixstargetindex < levelbuilders.nphixstargets[lowerionlower_uniquelevelindex];
         phixstargetindex++) {
      const int upperlevel =
          tmpallphixstargets[levelbuilders.phixstargetstart[lowerionlower_uniquelevelindex] + phixstargetindex]
              .levelindex;
      if (upperlevel > get_maxrecombininglevel(element, lowerion + 1)) {
        globals::elements[element].ions[lowerion + 1].maxrecombininglevel = upperlevel;
      }
    }
  }

  *mem_usage_phixs += (levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] * sizeof(double)) + sizeof(int);
  *mem_usage_phixs += globals::NPHIXSPOINTS * sizeof(float);
  globals::nbfcontinua += levelbuilders.nphixstargets[lowerionlower_uniquelevelindex];
  if (lowerlevel == 0 && levelbuilders.nphixstargets[lowerionlower_uniquelevelindex] > 0) {
    globals::nbfcontinua_ground++;
  }
}

void read_phixs_file(const int phixs_file_version, const int phixs_groundstate_index_in,
                     std::vector<float>& tmpallphixs, std::vector<PhotoionTarget>& tmpallphixstargets,
                     std::vector<int>& ion_minphixslevel_infile, const PhixsLevelBuilders& levelbuilders) {
  const auto* const phixs_filename = phixsdata_filenames[phixs_file_version];
  printlnlog("reading phixs data from {}", phixs_filename);

  auto phixsfile = istream_required(phixs_filename);
  std::string phixsline;
  std::istringstream ssline;
  auto mem_usage_phixs = 0ZU;

  if (phixs_file_version == 1 && phixs_file_version_exists[2]) {
    printlnlog(
        "using NPHIXSPOINTS = {} and NPHIXSNUINCREMENT = {:g} from phixsdata_v2.txt to interpolate phixsdata.txt data",
        globals::NPHIXSPOINTS, globals::NPHIXSNUINCREMENT);
    last_phixs_nuovernuedge = (1.0 + (globals::NPHIXSNUINCREMENT * (globals::NPHIXSPOINTS - 1)));
  } else if (phixs_file_version == 1) {
    globals::NPHIXSPOINTS = 100;
    globals::NPHIXSNUINCREMENT = .1;
    // not exactly where the last point is, but classic integrals go from nu_edge to 10*nu_edge
    last_phixs_nuovernuedge = 10;
    printlnlog("using NPHIXSPOINTS = {} and NPHIXSNUINCREMENT = {:g} set in input.cc", globals::NPHIXSPOINTS,
               globals::NPHIXSNUINCREMENT);
  } else {
    if (!(phixsfile >> globals::NPHIXSPOINTS >> globals::NPHIXSNUINCREMENT)) {
      fatal_crash(
          "phixsdata_v2.txt must start with the point count NPHIXSPOINTS and the increment NPHIXSNUINCREMENT, with no "
          "comment line before them, but the program cannot read these two numbers");
    }
    if (globals::NPHIXSPOINTS <= 0 || !(globals::NPHIXSNUINCREMENT > 0.)) {
      fatal_crash(
          "phixsdata_v2.txt must start with a positive point count NPHIXSPOINTS and a positive increment "
          "NPHIXSNUINCREMENT, but the values are {} and {:g}",
          globals::NPHIXSPOINTS, globals::NPHIXSNUINCREMENT);
    }
    last_phixs_nuovernuedge = (1.0 + (globals::NPHIXSNUINCREMENT * (globals::NPHIXSPOINTS - 1)));
  }

  int Z = -1;
  int upperionstage = -1;
  int upperlevel_in = -1;
  int lowerionstage = -1;
  int lowerlevel_in = -1;
  double phixs_threshold_ev = -1;  // currently just ignored, and epsilon is used instead
  while (true) {
    int nphixspoints_inputtable = 0;
    if (!get_noncommentline(phixsfile, phixsline)) {
      break;
    }
    ssline.clear();
    ssline.str(phixsline);
    const bool header_read_ok = (phixs_file_version == 1)
                                    ? static_cast<bool>(ssline >> Z >> upperionstage >> upperlevel_in >>
                                                        lowerionstage >> lowerlevel_in >> nphixspoints_inputtable)
                                    : static_cast<bool>(ssline >> Z >> upperionstage >> upperlevel_in >>
                                                        lowerionstage >> lowerlevel_in >> phixs_threshold_ev);
    if (phixs_file_version != 1) {
      nphixspoints_inputtable = globals::NPHIXSPOINTS;
    }
    // the continuum is stored for the lower ion, and its upper ion is always the next ion
    if (!header_read_ok || nphixspoints_inputtable <= 0 || Z <= 0 || lowerionstage < 1 ||
        upperionstage != lowerionstage + 1) {
      fatal_crash(
          "{} has the table header '{}'. A header needs Z > 0, lowerionstage >= 1, upperionstage = lowerionstage + 1, "
          "and {} in the sixth column",
          phixs_filename, phixsline, phixs_file_version == 1 ? "a positive point count" : "the threshold energy in eV");
    }

    const int element = get_elementindex(Z);

    // store only photoionisation crosssections for elements that are part of the current model atom
    bool skip_this_phixs_table = true;  // will be set to false for good data
    if (element >= 0 && get_nions(element) > 0) {
      // translate read-in ionstages to ion indices

      const int upperion = upperionstage - get_ionstage(element, 0);
      const int lowerion = lowerionstage - get_ionstage(element, 0);
      const int lowerlevel = lowerlevel_in - phixs_groundstate_index_in;
      if (lowerlevel < 0) {
        fatal_crash("{} has the table header '{}', but the level numbers must start at {}", phixs_filename, phixsline,
                    phixs_groundstate_index_in);
      }

      // record the lowest level the file supplies a table for in each included ion, before any filtering on
      // retained levels, so that mismatched level numbering can be detected even if the misnumbered table would
      // be filtered out
      if (lowerion >= 0 && lowerion < get_nions(element)) {
        const auto lowerion_uniqueionindex = get_uniqueionindex(element, lowerion);
        ion_minphixslevel_infile[lowerion_uniqueionindex] =
            std::min(ion_minphixslevel_infile[lowerion_uniqueionindex], lowerlevel);
      }

      // store only photoionisation crosssections for ions that are part of the current model atom
      if (lowerion >= 0 && upperion < get_nions(element) && lowerlevel < get_nlevels_ionising(element, lowerion)) {
        read_phixs_data_table(phixsfile, nphixspoints_inputtable, element, lowerion, lowerlevel, upperion,
                              upperlevel_in, tmpallphixs, tmpallphixstargets, &mem_usage_phixs, phixs_file_version,
                              phixs_groundstate_index_in, levelbuilders);

        skip_this_phixs_table = false;
      }
    }

    if (skip_this_phixs_table) {  // for ions or elements that are not part of the current model atom, proceed through
                                  // the table and throw away the data
      bool table_read_ok = true;
      if (upperlevel_in < 0) {  // a table of target states and probabilities will follow, so read past those lines
        int nphixstargets = 0;
        table_read_ok = get_noncommentline(phixsfile, phixsline);
        ssline.clear();
        ssline.str(phixsline);
        table_read_ok = table_read_ok && static_cast<bool>(ssline >> nphixstargets);
        for (int i = 0; table_read_ok && i < nphixstargets; i++) {
          table_read_ok = get_noncommentline(phixsfile, phixsline);
        }
      }
      // skip through cross section list
      for (int i = 0; table_read_ok && i < nphixspoints_inputtable; i++) {
        if (phixs_file_version == 1) {
          table_read_ok = get_noncommentline(phixsfile, phixsline);
        } else {
          // one day we might want to put all of the cross section points onto a single line, so don't use getline here
          float phixs = 0;
          table_read_ok = static_cast<bool>(phixsfile >> phixs);
        }
      }
      if (!table_read_ok) {
        fatal_crash("{} ends or has an unreadable value in the table of Z={} ionstage {} level {}", phixs_filename, Z,
                    lowerionstage, lowerlevel_in - phixs_groundstate_index_in);
      }
    }
  }

  printlnlog("[info] mem_usage: photoionisation tables occupy {:.3f} MB", mem_usage_phixs / 1024. / 1024.);
}

void read_ion_levels(std::istream& adata, const int element, const int ion, const int nions, const int nlevels,
                     int nlevelsmax, const double energyoffset_ev, const double ionpot_ev,
                     std::vector<TempEnergyLevel>& temp_alllevels) {
  std::string line;
  static std::istringstream ssline;
  // The count nlevels_ionising covers the first levels of the ion, so it is only correct when the level energies
  // increase with the level index. A level with a lower energy than the previous level gives a warning.
  double prev_levelenergy_ev = -std::numeric_limits<double>::infinity();
  const int atomic_number = get_atomicnumber(element);
  const int ionstage = get_ionstage(element, ion);
  for (int level = 0; level < nlevels; level++) {
    int levelindex_in = 0;
    double levelenergy_ev{NAN};
    float statweight{NAN};
    int ntransitions = 0;
    if (!get_noncommentline(adata, line)) {
      fatal_crash("adata.txt ends after {} of the {} levels of Z={} ionstage {}", level, nlevels, atomic_number,
                  ionstage);
    }
    ssline.clear();
    ssline.str(line);
    if (!(ssline >> levelindex_in >> levelenergy_ev >> statweight >> ntransitions)) {
      fatal_crash(
          "adata.txt: Z={} ionstage {} has the level line '{}', but a level line needs the level number, the energy, "
          "the statistical weight, and the transition count",
          atomic_number, ionstage, line);
    }
    if (groundstate_index_in < 0) {
      // this is the first level line of the whole file, so level == 0 and levelindex_in is the ground state index
      if (levelindex_in != 0 && levelindex_in != 1) {
        fatal_crash("adata.txt: the first level of Z={} ionstage {} has the number {}, but it must be 0 or 1",
                    atomic_number, ionstage, levelindex_in);
      }
      groundstate_index_in = levelindex_in;
      printlnlog("adata.txt: autodetected level numbering starting from {}", groundstate_index_in);
    }
    if (levelindex_in != level + groundstate_index_in) {
      fatal_crash(
          "adata.txt: Z={} ionstage {} has the level number {} where the number {} is next. The ion header must give "
          "the correct level count",
          atomic_number, ionstage, levelindex_in, level + groundstate_index_in);
    }

    if (level < nlevelsmax) {
      if (!(statweight > 0.)) {
        fatal_crash("adata.txt: Z={} ionstage {} level {} has the statistical weight {:g}, but it must be positive",
                    atomic_number, ionstage, level, statweight);
      }
      const double levelepsilon = (energyoffset_ev + levelenergy_ev) * EV;
      assert_always(std::ssize(temp_alllevels) == get_ionuniquelevelindexstart(element, ion) + level);
      temp_alllevels.push_back({
          .epsilon = levelepsilon,
          .ndowntrans = 0,
          .nuptrans = 0,
          .stat_weight = statweight,
      });

      // The level contributes to the ionisinglevels if its energy
      // is below the ionisation potential and the level doesn't belong to the topmost ion included.
      // Rate coefficients are only available for ionising levels.
      if (levelenergy_ev < ionpot_ev && ion < nions - 1) {
        globals::elements[element].ions[ion].nlevels_ionising++;
      }
      if (levelenergy_ev < prev_levelenergy_ev) {
        printlnlog(
            "[warning] adata.txt: Z={} ionstage {}: level {} has energy {:g} eV, below the previous level energy {:g} "
            "eV. The count of ionising levels needs energies that increase with the level index. The code ignores "
            "each transition whose upper level has an energy equal to or below the energy of its lower level",
            atomic_number, ionstage, level, levelenergy_ev, prev_levelenergy_ev);
      }
      prev_levelenergy_ev = levelenergy_ev;
    }
  }
}

void read_ion_transitions(std::istream& ftransitiondata, const int ion_transition_count_in_file,
                          std::vector<IonTransitionsInput>& iontransitiontable, const int nlevels_requiretransitions,
                          const int nlevelskept, const int atomicnumber, const int ionstage,
                          const int nlevels_in_file) {
  iontransitiontable.clear();
  iontransitiontable.reserve(ion_transition_count_in_file);
  bool found_groundstate_lower = false;

  std::string line;

  // will be autodetected from first table row. old format had an index column and no collstr or forbidden columns
  bool oldtransitionformat = false;

  for (int i = 0; i < ion_transition_count_in_file; i++) {
    int lower_in = -1;
    int upper_in = -1;
    float A = 0;
    float coll_str = -1.;
    int intforbidden = 0;
    if (!getline(ftransitiondata, line)) {
      fatal_crash("transitiondata.txt ends after {} of the {} transitions of Z={} ionstage {}", i,
                  ion_transition_count_in_file, atomicnumber, ionstage);
    }
    if (i == 0) {
      int column_count = 0;
      auto remainder = std::string_view{line};
      double dummy{};
      while (parse_next_token(remainder, dummy)) {
        column_count++;
      }
      if (column_count != 4 && column_count != 5) {
        fatal_crash(
            "transitiondata.txt: the first transition of Z={} ionstage {} has {} columns in the line '{}', but a "
            "transition line must have 4 or 5 columns",
            atomicnumber, ionstage, column_count, line);
      }
      oldtransitionformat = (column_count == 4);
    }
    auto remainder = std::string_view{line};
    bool transition_read_ok = false;
    if (!oldtransitionformat) {
      transition_read_ok = parse_next_token(remainder, lower_in) && parse_next_token(remainder, upper_in) &&
                           parse_next_token(remainder, A) && parse_next_token(remainder, coll_str) &&
                           parse_next_token(remainder, intforbidden);
    } else {
      int transindex = 0;  // not used
      transition_read_ok = parse_next_token(remainder, transindex) && parse_next_token(remainder, lower_in) &&
                           parse_next_token(remainder, upper_in) && parse_next_token(remainder, A);
    }
    if (!transition_read_ok) {
      fatal_crash("transitiondata.txt: Z={} ionstage {} has the unreadable transition line '{}'", atomicnumber,
                  ionstage, line);
    }
    if (!(A >= 0) || (intforbidden != 0 && intforbidden != 1)) {
      fatal_crash(
          "transitiondata.txt: Z={} ionstage {} has the transition line '{}'. The A value must be zero or positive, "
          "and the forbidden flag must be 0 or 1",
          atomicnumber, ionstage, line);
    }
    const int lower = lower_in - groundstate_index_in;
    const int upper = upper_in - groundstate_index_in;
    if (lower < 0 || lower >= upper) {
      fatal_crash(
          "transitiondata.txt: Z={} ionstage {} has the transition line '{}'. The lower level must be at least {} and "
          "below the upper level",
          atomicnumber, ionstage, line, groundstate_index_in);
    }
    found_groundstate_lower = found_groundstate_lower || (lower == 0);
    if (upper >= nlevels_in_file) {
      fatal_crash(
          "transitiondata.txt: Z={} ionstage {}: transition {} -> {} refers to a level beyond the {} levels of "
          "this ion in adata.txt. The level numbering may not match the ground state index {} detected from adata.txt",
          atomicnumber, ionstage, lower, upper, nlevels_in_file, groundstate_index_in);
    }
    if (lower >= nlevelskept || upper >= nlevelskept) {
      continue;
    }
    iontransitiontable.push_back(
        {.lower = lower, .upper = upper, .A = A, .coll_str = coll_str, .forbidden = (intforbidden == 1)});
  }

  // if the ion has any transitions then the ground state is normally the lower level of at least one of them. A
  // sparse table could legitimately omit the ground state (missing transitions are filled in below), so warn
  // without aborting
  if (ion_transition_count_in_file > 0 && !found_groundstate_lower) {
    printlnlog(
        "[warning] transitiondata.txt: Z={} ionstage {}: no transition has the ground state as its lower level. Check "
        "that the level numbering matches adata.txt, which starts at {}",
        atomicnumber, ionstage, groundstate_index_in);
  }

  // The key (lower, upper) is not unique. add_transitions_to_unsorted_linelist() sums the A-values of the duplicate
  // rows in table order and keeps the forbidden flag of the first row, so the order of equal keys must not depend
  // on the sort implementation.
  const auto proj_lowerupper = [](const IonTransitionsInput& t) { return std::tie(t.lower, t.upper); };
  std::ranges::SORT_OR_STABLE_SORT(iontransitiontable, std::less<>{}, proj_lowerupper);

  assert_always(nlevels_requiretransitions <= nlevelskept);

  const auto old_transitioncount = std::ssize(iontransitiontable);
  for (int lower = 0; lower < nlevels_requiretransitions; lower++) {
    for (int upper = lower + 1; upper < nlevelskept; upper++) {
      // binary search the sorted table read from the file (excluding any pairs appended by this loop)
      const bool transition_exists =
          std::ranges::binary_search(iontransitiontable.begin(), iontransitiontable.begin() + old_transitioncount,
                                     std::tuple{lower, upper}, std::ranges::less{}, proj_lowerupper);
      if (!transition_exists) {
        iontransitiontable.push_back({.lower = lower, .upper = upper, .A = 0., .coll_str = -2., .forbidden = true});
      }
    }
  }
  const auto added_transitions = std::ssize(iontransitiontable) - old_transitioncount;
  if (added_transitions > 0) {
    printlnlog("[info] added {} missing transitions with A=0 to iontransitiontable", added_transitions);
    std::ranges::SORT_OR_STABLE_SORT(iontransitiontable, std::less<>{}, proj_lowerupper);
  }
}

void add_transitions_to_unsorted_linelist(const int element, const int ion,
                                          const std::span<const IonTransitionsInput> iontransitiontable,
                                          std::vector<TempLineTransitionInput>& temp_linelist,
                                          std::vector<TempAllTransInput>& temp_alltranslist,
                                          std::span<TempEnergyLevel> temp_alllevels) {
  const auto nlevels = get_nlevels(element, ion);
  const auto ion_levels = std::span{temp_alllevels}.subspan(get_ionuniquelevelindexstart(element, ion), nlevels);

  const int nlines_initial = globals::nlines;
  ptrdiff_t ion_updowntranscount = 0;
  // pass 0 to get transition counts of each level
  // pass 1 to allocate and fill transition arrays
  for (int pass = 0; pass < 2; pass++) {
    globals::nlines = nlines_initial;
    if (pass == 1) {
      ptrdiff_t alltransindex = std::ssize(temp_alltranslist);
      temp_alltranslist.resize(std::ssize(temp_alltranslist) + ion_updowntranscount);
      assert_always(std::ssize(temp_alltranslist) >= std::ssize(temp_linelist));
      for (int level = 0; level < nlevels; level++) {
        ion_levels[level].alltrans_startdown = static_cast<int>(alltransindex);
        alltransindex += ion_levels[level].ndowntrans;
        alltransindex += ion_levels[level].nuptrans;

        ion_levels[level].ndowntrans = 0;
        ion_levels[level].nuptrans = 0;
      }
      assert_always(alltransindex < std::numeric_limits<int>::max());
    }

    // iontransitiontable is sorted by (lower, upper), so any duplicate transitions between the same
    // pair of levels are adjacent. Track the previous accepted transition to detect them.
    int prev_lower = -1;
    int prev_upper = -1;
    int prev_lineindex = -1;

    ion_updowntranscount = 0;
    for (const auto& transition : iontransitiontable) {
      const int upperlevel = transition.upper;
      const int lowerlevel = transition.lower;

      if ((lowerlevel >= nlevels) || (upperlevel >= nlevels)) {
        continue;
      }
      const double nu_trans = (ion_levels[upperlevel].epsilon - ion_levels[lowerlevel].epsilon) / H;
      if (!(nu_trans > 0)) {
        continue;
      }

      // a second transition between the same two levels goes into the previous line
      const bool is_duplicate = (lowerlevel == prev_lower && upperlevel == prev_upper);

      // absorption oscillator strength f_lu from A_ul via f_lu = (g_u/g_l) * m_e c^3 / (8 pi^2 e^2 nu^2) * A_ul
      const auto g_ratio = static_cast<double>(ion_levels[upperlevel].stat_weight) / ion_levels[lowerlevel].stat_weight;
      const auto f_lu = static_cast<float>(g_ratio * ME * pow3(CLIGHT) / (8 * pow2(QE * nu_trans * PI)) * transition.A);
      if (!std::isfinite(f_lu)) {
        fatal_crash(
            "transitiondata.txt: Z={} ionstage {} has the transition {} -> {} with A = {:g}, which gives the "
            "oscillator strength {:g}. The value must be finite",
            get_atomicnumber(element), get_ionstage(element, ion), lowerlevel, upperlevel, transition.A, f_lu);
      }

      if (!is_duplicate) {
        prev_lower = lowerlevel;
        prev_upper = upperlevel;
        prev_lineindex = globals::nlines++;

        const int nupperdowntrans = ion_levels[upperlevel].ndowntrans + 1;
        ion_levels[upperlevel].ndowntrans = nupperdowntrans;

        const int nloweruptrans = ion_levels[lowerlevel].nuptrans + 1;
        ion_levels[lowerlevel].nuptrans = nloweruptrans;

        ion_updowntranscount += 2;

        if (pass == 1) {
          temp_linelist.push_back({
              .nu = nu_trans,
              .einstein_A = transition.A,
              .elementindex = element,
              .ionindex = ion,
              .upperlevelindex = upperlevel,
              .lowerlevelindex = lowerlevel,
          });

          // (each transition's index into the frequency-sorted linelist is set later by create_shared_alltranslist)

          temp_alltranslist[ion_levels[upperlevel].alltrans_startdown + nupperdowntrans - 1] = {
              .targetlevelindex = lowerlevel,
              .einstein_A = transition.A,
              .coll_str = transition.coll_str,
              .osc_strength = f_lu,
              .forbidden = transition.forbidden,
          };
          const auto lowerstartup = ion_levels[lowerlevel].alltrans_startup();
          temp_alltranslist[lowerstartup + nloweruptrans - 1] = {
              .targetlevelindex = upperlevel,
              .einstein_A = transition.A,
              .coll_str = transition.coll_str,
              .osc_strength = f_lu,
              .forbidden = transition.forbidden,
          };
        }

      } else if (pass == 1) {
        // A second transition between the same pair of levels (e.g. from a different physical process):
        // combine it into the existing line. The duplicate immediately follows the first occurrence
        // (the table is sorted), so the transition entries filled most recently are the ones to update.

        auto& downtransition =
            temp_alltranslist[ion_levels[upperlevel].alltrans_startdown + ion_levels[upperlevel].ndowntrans - 1];

        assert_always(downtransition.targetlevelindex == lowerlevel);

        // the line opacity and the level transition rates must see the same total A
        temp_linelist[prev_lineindex].einstein_A += transition.A;
        downtransition.einstein_A += transition.A;
        downtransition.osc_strength += f_lu;
        downtransition.coll_str = std::max(downtransition.coll_str, transition.coll_str);

        const auto lowerstartup = ion_levels[lowerlevel].alltrans_startup();
        auto& uptransition = temp_alltranslist[lowerstartup + ion_levels[lowerlevel].nuptrans - 1];

        assert_always(uptransition.targetlevelindex == upperlevel);

        uptransition.einstein_A += transition.A;
        uptransition.osc_strength += f_lu;
        uptransition.coll_str = std::max(uptransition.coll_str, transition.coll_str);
      }
    }
  }
}

auto calculate_nlevels_groundterm(const int element, const int ion) -> int {
  const auto nlevels = get_nlevels(element, ion);
  const auto levelstart = get_ionuniquelevelindexstart(element, ion);
  return count_groundterm_levels(globals::alllevels.epsilon.subspan(levelstart, nlevels),
                                 globals::alllevels.statweight.subspan(levelstart, nlevels));
}

// Return the index of the ground-level continuum whose edge is closest to nu_edge of an excited level, or -1 if
// nu_edge is redder than the reddest ground-level continuum. groundcont_nu_edge is in ascending order (red to blue).
auto search_groundphixslist(const double nu_edge, const int element_in, const int ion_in, const int level_in) -> int {
  // an atomic dataset where no ground level has a photoionisation table leaves this list empty,
  // which the rest of the code allows for, so do not index into it before checking
  if (globals::nbfcontinua_ground <= 0) {
    return -1;
  }

  const auto i = static_cast<int>(std::ranges::upper_bound(globals::groundcont_nu_edge, nu_edge) -
                                  globals::groundcont_nu_edge.begin());
  if (i == 0) {
    return -1;
  }

  if (i == globals::nbfcontinua_ground) {
    // an excited level with an edge at or above the bluest ground-level edge is a sign of a second level at the
    // ground energy
    fatal_crash(
        "search_groundphixslist: element {}, ion {}, level {} has edge frequency {:g} at or above the bluest "
        "ground-level continuum (element {}, ion {}, nu_edge {:g})",
        element_in, ion_in, level_in, nu_edge, groundcont_element[i - 1], groundcont_ion[i - 1],
        globals::groundcont_nu_edge[i - 1]);
  }

  const double left_diff = nu_edge - globals::groundcont_nu_edge[i - 1];
  const double right_diff = globals::groundcont_nu_edge[i] - nu_edge;
  return (left_diff <= right_diff) ? i - 1 : i;
}

// set up the photoionisation continuum list, sorted by edge frequency, and the ground level continuum lists
void setup_phixs_list() {
  printlnlog("[info] setup_phixs_list: number of bfcontinua {}", globals::nbfcontinua);
  printlnlog("[info] setup_phixs_list: number of ground-level bfcontinua {}", globals::nbfcontinua_ground);

  struct TempPhotoionTransitionInput {
    double nu_edge;
    int element;
    int ion;
    int level;
    int phixstargetindex;
    int upperlevel;
    int uniquelevelindex;
    double probability;
    int groundcontestimindex;
  };

  auto groundcont_nu_edge = MPI_shared_array<double>(globals::nbfcontinua_ground);
  groundcont_element = MPI_shared_array<int>(globals::nbfcontinua_ground);
  groundcont_ion = MPI_shared_array<int>(globals::nbfcontinua_ground);

  // filled in by the node leaders below, then published as a read-only globals::alllevels member
  auto alllevels_closestgroundlevelcont = MPI_shared_array<int>(std::ssize(globals::alllevels.epsilon), -1);

  if (globals::rank_in_node == 0) {
    int nextgroundcontindex = 0;
    for (int element = 0; element < get_nelements(); element++) {
      const int nions = get_nions(element);
      for (int ion = 0; ion < nions - 1; ion++) {
        const int level = 0;
        const int nphixstargets = get_nphixstargets(element, ion, level);
        if (nphixstargets == 0) {
          continue;
        }
        const double E_threshold = get_phixs_threshold(element, ion, level, 0);
        const double nu_edge = E_threshold / H;

        assert_testmodeonly(nextgroundcontindex < globals::nbfcontinua_ground);
        groundcont_nu_edge[nextgroundcontindex] = nu_edge;
        groundcont_element[nextgroundcontindex] = element;
        groundcont_ion[nextgroundcontindex] = ion;
        nextgroundcontindex++;
      }
    }
    assert_always(nextgroundcontindex == globals::nbfcontinua_ground);
    // the element and the ion make the key unique when two ions have an equal threshold
    std::ranges::sort(std::views::zip(groundcont_nu_edge, groundcont_element, groundcont_ion));
  }
  MPI_Barrier_node();
  globals::groundcont_nu_edge = std::move(groundcont_nu_edge);

  auto allcont = MPI_shared_array<TempPhotoionTransitionInput>(globals::nbfcontinua);
  printlnlog("[info] mem_usage: photoionisation list occupies {:.3f} MB",
             globals::nbfcontinua * (sizeof(TempPhotoionTransitionInput)) / 1024. / 1024.);
  const auto groundcontindices = std::ranges::iota_view{0, globals::nbfcontinua_ground};
  // the continuum list, ion ground continuum indices, and closest ground level continua are all in node-shared
  // memory, so only the node leaders fill them (synchronised by the barriers below)
  if (globals::rank_in_node == 0) {
    int allcontindex = 0;
    for (int element = 0; element < get_nelements(); element++) {
      const int nions = get_nions(element);
      for (int ion = 0; ion < nions - 1; ion++) {
        int groundcontindex = static_cast<int>(std::ranges::find_if(groundcontindices,
                                                                    [=](const auto& i) {
                                                                      return (groundcont_element[i] == element) &&
                                                                             (groundcont_ion[i] == ion);
                                                                    }) -
                                               groundcontindices.begin());
        if (groundcontindex >= globals::nbfcontinua_ground) {
          groundcontindex = -1;
        }
        globals::elements[element].ions[ion].groundcontindex = groundcontindex;
        const int nlevels = get_nlevels_ionising(element, ion);
        for (int level = 0; level < nlevels; level++) {
          const auto uniquelevelindex = get_uniquelevelindex(element, ion, level);
          const int nphixstargets = get_nphixstargets(uniquelevelindex);

          // nlevels_ionising comes from the level energies alone, so a level below the threshold can still
          // have no photoionisation table, and get_phixs_threshold() must not be called for those (their
          // phixstargetstart is still the -1 sentinel)
          if (nphixstargets == 0) {
            continue;
          }

          if constexpr (USE_LUT_PHOTOION || USE_ION_BFHEATING_ESTIMATORS) {
            // depends only on the level, so it is found once here rather than once per target below
            const double nu_edge_target0 = get_phixs_threshold(element, ion, level, 0) / H;
            // the ground level uses the ion's own slot, because two ions can have an identical ground threshold
            alllevels_closestgroundlevelcont[uniquelevelindex] =
                (level == 0) ? groundcontindex : search_groundphixslist(nu_edge_target0, element, ion, level);
          }

          for (int phixstargetindex = 0; phixstargetindex < nphixstargets; phixstargetindex++) {
            assert_always(allcontindex < std::ssize(allcont));

            // See AllCont::groundcontestimindex. The value stays -1 when no option enables an
            // estimator, because the estimator arrays then do not exist.
            const int groundcontestimindex =
                (level == 0 && phixstargetindex == 0 && (USE_LUT_PHOTOION || USE_ION_BFHEATING_ESTIMATORS))
                    ? groundcontindex
                    : -1;

            allcont[allcontindex] = {
                .nu_edge = get_phixs_threshold(element, ion, level, phixstargetindex) / H,
                .element = element,
                .ion = ion,
                .level = level,
                .phixstargetindex = phixstargetindex,
                .upperlevel = get_phixsupperlevel(uniquelevelindex, phixstargetindex),
                .uniquelevelindex = uniquelevelindex,
                .probability = get_phixsprobability(uniquelevelindex, phixstargetindex),
                .groundcontestimindex = groundcontestimindex,
            };

            allcontindex++;
          }
        }
      }
    }

    assert_always(allcontindex == globals::nbfcontinua);
  }
  MPI_Barrier_node();
  globals::alllevels.closestgroundlevelcont = std::move(alllevels_closestgroundlevelcont);

  assert_always(globals::nbfcontinua >= 0);  // was initialised as -1 before startup
  // just so that clang-tidy doesn't throw errors on the assumption that nbfcontinua is changing
  const auto nbfcontinua = globals::nbfcontinua;

  if (nbfcontinua > 0) {
    // indices above were temporary only. continuum index should be to the sorted list
    if (globals::rank_in_node == 0) {
      std::ranges::SORT_OR_STABLE_SORT(allcont, std::ranges::less{}, &TempPhotoionTransitionInput::nu_edge);
    }
    MPI_Barrier_node();

    auto allcont_nu_edge = MPI_shared_array<double>(nbfcontinua);
    auto allcont_element = MPI_shared_array<int>(nbfcontinua);
    auto allcont_ion = MPI_shared_array<int>(nbfcontinua);
    auto allcont_level = MPI_shared_array<int>(nbfcontinua);
    auto allcont_phixstargetindex = MPI_shared_array<int>(nbfcontinua);
    auto allcont_upperlevel = MPI_shared_array<int>(nbfcontinua);
    auto allcont_uniquelevelindex = MPI_shared_array<int>(nbfcontinua);
    auto allcont_probability = MPI_shared_array<double>(nbfcontinua);
    auto allcont_groundcontestimindex = MPI_shared_array<int>(nbfcontinua);
    if (globals::rank_in_node == 0) {
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::nu_edge), allcont_nu_edge.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::element), allcont_element.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::ion), allcont_ion.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::level), allcont_level.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::phixstargetindex),
                        allcont_phixstargetindex.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::upperlevel),
                        allcont_upperlevel.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::uniquelevelindex),
                        allcont_uniquelevelindex.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::probability),
                        allcont_probability.begin());
      std::ranges::copy(std::views::transform(allcont, &TempPhotoionTransitionInput::groundcontestimindex),
                        allcont_groundcontestimindex.begin());
    }
    MPI_Barrier_node();
    globals::allcont.nu_edge = std::move(allcont_nu_edge);
    globals::allcont.element = std::move(allcont_element);
    globals::allcont.ion = std::move(allcont_ion);
    globals::allcont.level = std::move(allcont_level);
    globals::allcont.phixstargetindex = std::move(allcont_phixstargetindex);
    globals::allcont.upperlevel = std::move(allcont_upperlevel);
    globals::allcont.uniquelevelindex = std::move(allcont_uniquelevelindex);
    globals::allcont.probability = std::move(allcont_probability);
    globals::allcont.groundcontestimindex = std::move(allcont_groundcontestimindex);

    auto allcont_bfestimindex = MPI_shared_array<int>(nbfcontinua);
    std::vector<double> temp_bfestim_nu_edge;
    if (globals::rank_in_node == 0) {
      for (int i = 0; i < nbfcontinua; i++) {
        if (DETAILED_BF_ESTIMATORS_FIRST_TIMESTEP.has_value() &&
            DETAILED_BF_ESTIMATORS_LEVEL_SELECTED(get_atomicnumber(globals::allcont.element[i]),
                                                  get_ionstage(globals::allcont.element[i], globals::allcont.ion[i]),
                                                  globals::allcont.level[i])) {
          allcont_bfestimindex[i] = static_cast<int>(temp_bfestim_nu_edge.size());
          temp_bfestim_nu_edge.push_back(globals::allcont.nu_edge[i]);
        } else {
          allcont_bfestimindex[i] = -1;
        }
      }
    }
    globals::allcont.bfestimindex = std::move(allcont_bfestimindex);
    auto bfestimcount = std::ssize(temp_bfestim_nu_edge);
    MPI_Bcast_safe(bfestimcount, 0, globals::mpi_comm_node);
    auto bfestim_nu_edge = MPI_shared_array<double>(bfestimcount);
    if (globals::rank_in_node == 0) {
      std::ranges::copy(temp_bfestim_nu_edge, bfestim_nu_edge.begin());
    }
    MPI_Barrier_node();
    globals::bfestim_nu_edge = std::move(bfestim_nu_edge);

    setup_photoion_luts();
  }
  printlnlog("[info] bound-free estimators track bfestimcount {} photoionisation transitions",
             globals::bfestim_nu_edge.size());
}

void read_autoion_data() {
  // filled in below and published as read-only globals::alllevels members (with no autoion.txt, the
  // initial values are published as-is)
  const auto uniquelevelcount = std::ssize(globals::alllevels.epsilon);
  auto alllevels_allautoion_start = MPI_shared_array<int>(uniquelevelcount, -1);
  auto alllevels_nautoiondowntrans = MPI_shared_array<int>(uniquelevelcount, 0);

  // read in autoionisation rate data
  const bool have_autoion_file = inputfile_exists("autoion.txt");

  std::vector<globals::LevelAutoion> temp_allautoion;

  // only the node leaders parse the file, counting transitions into rank-local arrays and publishing them to the
  // node-shared arrays below
  std::vector<int> temp_nautoiondowntrans;
  std::vector<int> temp_allautoion_start;
  ptrdiff_t nautoion_stored = 0;  // for the collective node-shared allocation below

  if (have_autoion_file && globals::rank_in_node == 0) {
    temp_nautoiondowntrans.assign(uniquelevelcount, 0);
    temp_allautoion_start.assign(uniquelevelcount, -1);

    printlnlog("Reading autoion.txt for autoionisation data.");
    auto autoionfile = istream_required("autoion.txt");
    std::string autoionline;
    int autoion_transitions_read = 0;

    // the transitions of the included ions, with the level numbers of the file
    std::vector<AutoionTransitionInput> autoion_transitions_in;

    // highest autoionising level of each included ion, with the level numbering of the file
    auto ion_max_autoionlevel_in = std::vector<int>(get_includedions(), -1);

    // a level number 0 in any row shows that the file numbers the levels from 0
    bool has_level_number_zero = false;

    while (get_noncommentline(autoionfile, autoionline)) {
      int Z = -1;
      int upperionstage = -1;
      int upperlevel_in = -1;
      int lowerionstage = -1;
      int lowerlevel_in = -1;
      double autoion_A = -1;
      if (!(std::istringstream(autoionline) >> Z >> upperionstage >> upperlevel_in >> lowerionstage >> lowerlevel_in >>
            autoion_A) ||
          Z <= 0 || lowerionstage < 1 || upperionstage <= lowerionstage || lowerlevel_in < 0 || upperlevel_in < 0 ||
          !(autoion_A >= 0)) {
        fatal_crash(
            "autoion.txt has the line '{}'. A line needs Z > 0, an upper ionstage above the lower ionstage >= 1, "
            "level numbers that are zero or positive, and a rate that is zero or positive",
            autoionline);
      }
      autoion_transitions_read++;

      has_level_number_zero = has_level_number_zero || lowerlevel_in == 0 || upperlevel_in == 0;

      const int element = get_elementindex(Z);

      if (element >= 0 && get_nions(element) > 0) {
        // translate read-in ionstages to ion indices
        const int upperion = upperionstage - get_ionstage(element, 0);
        const int lowerion = lowerionstage - get_ionstage(element, 0);
        // store only for ions that are part of the current model atom
        if (lowerion >= 0 && upperion < get_nions(element)) {
          const auto lower_uniqueionindex = get_uniqueionindex(element, lowerion);
          ion_max_autoionlevel_in[lower_uniqueionindex] =
              std::max(ion_max_autoionlevel_in[lower_uniqueionindex], lowerlevel_in);
          autoion_transitions_in.push_back({
              .element = element,
              .lowerion = lowerion,
              .upperion = upperion,
              .lowerlevel_in = lowerlevel_in,
              .upperlevel_in = upperlevel_in,
              .autoion_A = autoion_A,
          });
        }
      }
    }

    const int autoion_groundstate_index_in = has_level_number_zero ? 0 : 1;
    printlnlog("autoion.txt: autodetected level numbering starting from {}", autoion_groundstate_index_in);

    // The autoionising levels of an ion are a contiguous block that ends at the highest level of the ion (asserted
    // below). This check also stops a file whose numbering does not agree with the detected numbering.
    for (int uniqueionindex = 0; uniqueionindex < get_includedions(); uniqueionindex++) {
      const auto max_autoionlevel_in = ion_max_autoionlevel_in[uniqueionindex];
      const auto [element, ion] = get_ionfromuniqueionindex(uniqueionindex);
      if (max_autoionlevel_in >= 0 &&
          max_autoionlevel_in - autoion_groundstate_index_in != get_nlevels(element, ion) - 1) {
        fatal_crash(
            "autoion.txt: Z={} ionstage {}: the highest autoionising level {} is not the highest level {} of the ion. "
            "The level numbering of autoion.txt starts at {}, because the file has {} level number 0",
            get_atomicnumber(element), get_ionstage(element, ion), max_autoionlevel_in - autoion_groundstate_index_in,
            get_nlevels(element, ion) - 1, autoion_groundstate_index_in, has_level_number_zero ? "a" : "no");
      }
    }

    bool allautoion_levels_are_not_nlte = true;
    bool allautoion_levels_are_nlte = true;
    for (const auto& transition_in : autoion_transitions_in) {
      const int element = transition_in.element;
      const int lowerion = transition_in.lowerion;
      const int upperion = transition_in.upperion;
      const int lowerlevel = transition_in.lowerlevel_in - autoion_groundstate_index_in;
      const int upperlevel = transition_in.upperlevel_in - autoion_groundstate_index_in;

      if (lowerlevel < 0 || lowerlevel >= get_nlevels(element, lowerion) || upperlevel < 0 ||
          upperlevel >= get_nlevels(element, upperion)) {
        fatal_crash(
            "autoion.txt: Z={} ionstage {} level {} to ionstage {} level {} is outside the model atom, which "
            "has {} and {} levels in these ions",
            get_atomicnumber(element), get_ionstage(element, lowerion), lowerlevel, get_ionstage(element, upperion),
            upperlevel, get_nlevels(element, lowerion), get_nlevels(element, upperion));
      }
      const bool level_is_nlte = is_nlte(element, lowerion, lowerlevel);
      allautoion_levels_are_not_nlte = allautoion_levels_are_not_nlte && !level_is_nlte;
      allautoion_levels_are_nlte = allautoion_levels_are_nlte && level_is_nlte;

      const auto lower_uniquelevelindex = get_uniquelevelindex(element, lowerion, lowerlevel);

      if (temp_allautoion_start[lower_uniquelevelindex] < 0) {
        //  this is the first autoionizing transition for this level, so set the start index
        temp_allautoion_start[lower_uniquelevelindex] = static_cast<int>(temp_allautoion.size());
      } else if (temp_allautoion_start[lower_uniquelevelindex] + temp_nautoiondowntrans[lower_uniquelevelindex] !=
                 std::ssize(temp_allautoion)) {
        // the readers of allautoion take the transitions of a level as one block from its start index
        fatal_crash(
            "autoion.txt: Z={} ionstage {} level {} has a transition after the transitions of a different "
            "level. Put the transitions of each level on consecutive lines",
            get_atomicnumber(element), get_ionstage(element, lowerion), lowerlevel);
      }

      temp_nautoiondowntrans[lower_uniquelevelindex] += 1;

      temp_allautoion.push_back({
          .autoion_A = static_cast<float>(transition_in.autoion_A),
          .upperionindex = upperion,
          .upperlevelindex = upperlevel,
      });
    }

    if (!allautoion_levels_are_not_nlte && !allautoion_levels_are_nlte) {
      fatal_crash(
          "autoion.txt: some autoionising levels are NLTE levels and others are LTE levels, but they must be all NLTE "
          "or all LTE. The NLTE options of artisoptions.h, e.g. ION_NLEVELS_EXCITED_NLTE, select the NLTE levels");
    }

    printlnlog("autoion.txt: read {} autoionisation transitions, stored {} for the included ions",
               autoion_transitions_read, temp_allautoion.size());

    nautoion_stored = std::ssize(temp_allautoion);
  }
  MPI_Bcast_safe(nautoion_stored, 0, globals::mpi_comm_node);

  globals::allautoion = MPI_shared_array<globals::LevelAutoion>(nautoion_stored);
  if (globals::rank_in_node == 0) {
    std::ranges::copy(temp_allautoion, globals::allautoion.begin());
    std::ranges::copy(temp_nautoiondowntrans, alllevels_nautoiondowntrans.begin());
    std::ranges::copy(temp_allautoion_start, alllevels_allautoion_start.begin());
  }
  MPI_Barrier_node();
  globals::alllevels.allautoion_start = std::move(alllevels_allautoion_start);
  globals::alllevels.nautoiondowntrans = std::move(alllevels_nautoiondowntrans);

  // Count the autoionising levels of each ion. The NLTE solver gives each of them a slot, and
  // level_isautoionising() uses the count. Only the node leaders write the counts, because the ion data is
  // node-shared.

  if (have_autoion_file && globals::rank_in_node == 0) {
    // a level can have more than one autoionisation transition, so this sum can exceed the number of levels
    ptrdiff_t nautoiondowntrans_sum = 0;
    for (int element = 0; element < get_nelements(); element++) {
      const int nions = get_nions(element);
      for (int ion = 0; ion < nions; ion++) {
        const int nlevels = get_nlevels(element, ion);
        int nlevels_autoion = 0;
        for (int level = 0; level < nlevels; level++) {
          const auto level_is_autoionizing = get_nautoiondowntrans(element, ion, level) > 0;

          nautoiondowntrans_sum += get_nautoiondowntrans(element, ion, level);
          // once we have found one autoionizing level, all higher levels should also be autoionizing
          if (!level_is_autoionizing && nlevels_autoion > 0) {
            fatal_crash(
                "autoion.txt: Z={} ionstage {} level {} has no autoionisation transition, but a lower level has one. "
                "The autoionising levels of an ion must be its highest levels",
                get_atomicnumber(element), get_ionstage(element, ion), level);
          }
          if (level_is_autoionizing) {
            nlevels_autoion++;
          }
        }
        globals::elements[element].ions[ion].nlevels_autoion = nlevels_autoion;
      }
    }
    assert_always(nautoiondowntrans_sum == nautoion_stored);
  }
  MPI_Barrier_node();
}

void read_phixs_data() {
  globals::nbfcontinua_ground = 0;
  globals::nbfcontinua = 0;
  std::vector<float> tmpallphixs;
  std::vector<PhotoionTarget> tmpallphixstargets;

  // filled in by the node-leader-only parsing below, then published as read-only globals::alllevels members
  const auto uniquelevelcount = std::ssize(globals::alllevels.epsilon);
  auto alllevels_phixsstart = MPI_shared_array<int>(uniquelevelcount, -1);
  auto alllevels_nphixstargets = MPI_shared_array<int>(uniquelevelcount, 0);
  auto alllevels_phixstargetstart = MPI_shared_array<int>(uniquelevelcount, -1);
  auto alllevels_bflist_start = MPI_shared_array<int>(uniquelevelcount, -1);
  const auto levelbuilders = PhixsLevelBuilders{
      .phixsstart = alllevels_phixsstart.span(),
      .nphixstargets = alllevels_nphixstargets.span(),
      .phixstargetstart = alllevels_phixstargetstart.span(),
  };

  // read in photoionisation cross sections
  phixs_file_version_exists[0] = false;
  phixs_file_version_exists[1] = inputfile_exists(phixsdata_filenames[1]);
  phixs_file_version_exists[2] = inputfile_exists(phixsdata_filenames[2]);

  // just in case the file system was faulty and the ranks disagree on the existence of the files
  MPI_Allreduce_safe(phixs_file_version_exists, MPI_LOR, MPI_COMM_WORLD);
  if (!phixs_file_version_exists[1] && !phixs_file_version_exists[2]) {
    fatal_crash("the photoionisation data needs {} or {}. Put one of these files in the model folder.",
                phixsdata_filenames[1], phixsdata_filenames[2]);
  }
  if (phixs_file_version_exists[1] && phixs_file_version_exists[2]) {
    printlnlog(
        "Reading two phixs files: Reading phixsdata_v2.txt first so we use NPHIXSPOINTS and NPHIXSNUINCREMENT from "
        "phixsdata_v2.txt to interpolate the phixsdata.txt data");
  }

  // per phixs file version: lowest level of each included ion that the file supplies a cross-section table for,
  // recorded before any filtering on retained levels (INT_MAX where the file has no tables for the ion)
  auto ion_minphixslevel_infile = std::array<std::vector<int>, 3>{};
  for (const int v : {1, 2}) {
    ion_minphixslevel_infile[v].assign(get_includedions(), std::numeric_limits<int>::max());
  }

  // phixsdata.txt always numbers the levels from 1. phixsdata_v2.txt uses the numbering of adata.txt
  const auto phixs_groundstate_index_in = std::array{-1, 1, groundstate_index_in};

  // only the node leaders parse the phixs files: the level lists they populate are in node-shared memory, and the
  // rank-local totals parsed from the files are broadcast within the node below
  if (globals::rank_in_node == 0) {
    if (phixs_file_version_exists[2]) {
      read_phixs_file(2, phixs_groundstate_index_in[2], tmpallphixs, tmpallphixstargets, ion_minphixslevel_infile[2],
                      levelbuilders);
    }

    if (phixs_file_version_exists[1]) {
      read_phixs_file(1, phixs_groundstate_index_in[1], tmpallphixs, tmpallphixstargets, ion_minphixslevel_infile[1],
                      levelbuilders);
    }

    // every ion with any photoionisation data must include a cross-section from the ground state, so an excited
    // level having one without the ground state means the phixs data numbers levels differently from adata.txt.
    // Checked on the raw file contents (recorded before filtering on retained levels) so that a misnumbered ground
    // state table cannot be filtered out silently. A file relying on its companion phixs file for the ground state
    // table is allowed with a warning, since the combined dataset satisfies the invariant
    for (const int v : {1, 2}) {
      const int othv = 3 - v;
      for (int element = 0; element < get_nelements(); element++) {
        const int nions = get_nions(element);
        for (int ion = 0; ion < nions; ion++) {
          const auto uniqueionindex = get_uniqueionindex(element, ion);
          const auto minphixslevel = ion_minphixslevel_infile[v][uniqueionindex];
          if (minphixslevel == std::numeric_limits<int>::max() || minphixslevel == 0) {
            continue;  // the file has no tables for this ion, or it includes the ground state table
          }
          if (ion_minphixslevel_infile[othv][uniqueionindex] == 0) {
            printlnlog(
                "[warning] {}: Z={} ionstage {}: the file includes a cross-section for an excited level of this ion "
                "but the ground state table comes from {}. Check the level numbering of both files",
                phixsdata_filenames[v], get_atomicnumber(element), get_ionstage(element, ion),
                phixsdata_filenames[othv]);
          } else {
            fatal_crash(
                "{}: Z={} ionstage {}: the file includes a cross-section for an excited level of this ion but "
                "none for the ground state. The level numbering of the file must start at {}",
                phixsdata_filenames[v], get_atomicnumber(element), get_ionstage(element, ion),
                phixs_groundstate_index_in[v]);
          }
        }
      }
    }
  }

  // share the values parsed from the phixs file headers and the continuum totals with the other ranks in the node
  // (the node-shared level lists are synchronised by the barrier)
  MPI_Bcast_safe(globals::NPHIXSPOINTS, 0, globals::mpi_comm_node);
  MPI_Bcast_safe(globals::NPHIXSNUINCREMENT, 0, globals::mpi_comm_node);
  MPI_Bcast_safe(last_phixs_nuovernuedge, 0, globals::mpi_comm_node);
  MPI_Bcast_safe(globals::nbfcontinua, 0, globals::mpi_comm_node);
  MPI_Bcast_safe(globals::nbfcontinua_ground, 0, globals::mpi_comm_node);
  MPI_Barrier_node();

  // the writes are complete, so publish as read-only
  globals::alllevels.phixsstart = std::move(alllevels_phixsstart);
  globals::alllevels.nphixstargets = std::move(alllevels_nphixstargets);
  globals::alllevels.phixstargetstart = std::move(alllevels_phixstargetstart);

  int cont_index = 0;
  ptrdiff_t nbftables = 0;
  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      const int nlevels = get_nlevels(element, ion);
      for (int level = 0; level < nlevels; level++) {
        const int nphixstargets = get_nphixstargets(element, ion, level);
        const auto uniquelevelindex = get_uniquelevelindex(element, ion, level);
        if (globals::rank_in_node == 0) {
          alllevels_bflist_start[uniquelevelindex] = (nphixstargets > 0) ? cont_index : -1;
        }
        cont_index += nphixstargets;
        if (nphixstargets > 0) {
          nbftables++;
        }
      }
    }
  }
  if (globals::rank_in_node == 0) {
    assert_always(cont_index == std::ssize(tmpallphixstargets));
  }
  MPI_Barrier_node();
  globals::alllevels.bflist_start = std::move(alllevels_bflist_start);

  if (cont_index > 0) {
    // copy the photoionisation tables into one contiguous block of memory
    globals::allphixs = MPI_shared_array<float>(nbftables * globals::NPHIXSPOINTS);
    auto allphixstargets_levelindex = MPI_shared_array<int>(cont_index);
    auto allphixstargets_probability = MPI_shared_array<double>(cont_index);

    if (globals::rank_in_node == 0) {
      assert_always((nbftables * globals::NPHIXSPOINTS) == std::ssize(tmpallphixs));
      std::ranges::copy(tmpallphixs, globals::allphixs.begin());

      for (int i = 0; i < std::ssize(tmpallphixstargets); i++) {
        allphixstargets_levelindex[i] = tmpallphixstargets[i].levelindex;
        allphixstargets_probability[i] = tmpallphixstargets[i].probability;
      }
    }

    MPI_Barrier_node();
    globals::allphixstargets_levelindex = std::move(allphixstargets_levelindex);
    globals::allphixstargets_probability = std::move(allphixstargets_probability);
  }

  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      // below is just an extra warning consistency check
      const int nlevels_groundterm = globals::elements[element].ions[ion].nlevels_groundterm;

      // all levels in the ground term should be photoionisation targets from the lower ground state
      if (ion > 0 && ion < get_nions(element) - 1) {
        const int nphixstargets = get_nphixstargets(element, ion - 1, 0);
        if (nphixstargets > 0 && get_phixsupperlevel(element, ion - 1, 0, 0) == 0) {
          const int phixstargetlevels = get_phixsupperlevel(element, ion - 1, 0, nphixstargets - 1) + 1;

          if (nlevels_groundterm != phixstargetlevels) {
            printlnlog("[warning] Z={} ionstage {} nlevels_groundterm {} phixstargetlevels(ion-1) {}.",
                       get_atomicnumber(element), get_ionstage(element, ion), nlevels_groundterm, phixstargetlevels);
          }
        }
      }
    }
  }
}

auto read_compositiondata() -> std::vector<int> {
  auto compositionfile = istream_required("compositiondata.txt");

  // keep only the text to the left of a # character
  std::stringstream compositiondata;
  std::string line;
  while (get_noncommentline(compositionfile, line)) {
    compositiondata << line.substr(0, line.find('#')) << '\n';
  }

  int nelements_in = 0;
  if (!(compositiondata >> nelements_in)) {
    fatal_crash("compositiondata.txt must start with the number of elements");
  }
  if (nelements_in <= 0) {
    fatal_crash("compositiondata.txt gives {} elements, but the count must be positive", nelements_in);
  }
  globals::elements.resize(nelements_in);

  // Unused fields that the compositiondata.txt format still carries: ion stages come from the per-element
  // ranges below, and abundances from the model file.
  int T_preset = 0;
  int homogeneous_abundances = 0;
  if (!(compositiondata >> T_preset >> homogeneous_abundances)) {
    fatal_crash("compositiondata.txt has no readable T_preset and homogeneous_abundances after the number of elements");
  }
  if (T_preset != 0 || homogeneous_abundances != 0) {
    fatal_crash(
        "compositiondata.txt gives T_preset {} and homogeneous_abundances {} after the number of elements, but both "
        "must be 0",
        T_preset, homogeneous_abundances);
  }

  auto nlevelsmax_readin = std::vector<int>(get_nelements());
  auto nions_readin = std::vector<int>(get_nelements());
  int uniqueionindex = 0;  // index into list of all ions of all elements
  for (int element = 0; element < get_nelements(); element++) {
    // read information about the next element which should be stored to memory
    int atomicnumber = 0;
    int lowermost_ionstage = 0;
    int uppermost_ionstage = 0;
    // unused column; abundances come from the model file (still range-checked below)
    double uniformabundance{NAN};
    double mass_amu{NAN};
    if (!(compositiondata >> atomicnumber >> nions_readin[element] >> lowermost_ionstage >> uppermost_ionstage >>
          nlevelsmax_readin[element] >> uniformabundance >> mass_amu)) {
      fatal_crash("compositiondata.txt has {} elements, but the row of element {} is absent or unreadable",
                  nelements_in, element);
    }
    printlnlog("compositiondata.txt: Z {} nions {} lowermost {} uppermost {} nlevelsmax {}", atomicnumber,
               nions_readin[element], lowermost_ionstage, uppermost_ionstage, nlevelsmax_readin[element]);
    if (atomicnumber <= 0 || !(mass_amu > 0)) {
      fatal_crash("compositiondata.txt element {} has Z {} and mass {:g}, but both must be positive", element,
                  atomicnumber, mass_amu);
    }
    if (nions_readin[element] < 0 ||
        (nions_readin[element] > 0 && nions_readin[element] != (uppermost_ionstage - lowermost_ionstage + 1))) {
      fatal_crash(
          "compositiondata.txt element {} has nions {}, but it must be 0 or uppermost ionstage {} - lowermost ionstage "
          "{} + 1",
          element, nions_readin[element], uppermost_ionstage, lowermost_ionstage);
    }
    if (nions_readin[element] > 0 && (lowermost_ionstage < 1 || uppermost_ionstage > atomicnumber + 1)) {
      fatal_crash(
          "compositiondata.txt element {} has the ionstages {} to {}, but they must be in the range from 1 (neutral) "
          "to {} (the bare nucleus)",
          element, lowermost_ionstage, uppermost_ionstage, atomicnumber + 1);
    }
    if (!(uniformabundance >= 0)) {
      fatal_crash("compositiondata.txt element {} has the abundance {:g}, but it must be 0 or more", element,
                  uniformabundance);
    }

    globals::elements[element] = {
        .ions = {},  // this will be set later after the total number of ions is known for the block allocation
        .anumber = atomicnumber,
        .lowest_ionstage = lowermost_ionstage,
        .uniqueionindexstart = uniqueionindex,
        .initstablemeannucmass = static_cast<float>(mass_amu * AMU),
    };
    uniqueionindex += nions_readin[element];
  }

  allions = MPI_shared_array<Ion>(uniqueionindex);

  for (int element = 0; element < get_nelements(); element++) {
    globals::elements[element].ions =
        std::span{allions}.subspan(globals::elements[element].uniqueionindexstart, nions_readin[element]);
  }

  return nlevelsmax_readin;
}

void read_levels_and_transitions(std::vector<TempEnergyLevel>& temp_alllevels,
                                 std::vector<TempLineTransitionInput>& temp_linelist,
                                 std::vector<TempAllTransInput>& temp_alltranslist,
                                 const std::vector<int>& nlevelsmax_readin) {
  std::string line;
  std::istringstream ssline;
  globals::nlines = 0;
  std::vector<IonTransitionsInput> iontransitiontable;
  auto adata = istream_required("adata.txt");
  auto ftransitiondata = istream_required("transitiondata.txt");
  int uniquelevelindex = 0;  // index into list of all levels of all ions of all elements
  for (int element = 0; element < get_nelements(); element++) {
    // now read in data for all ions of the current element. before doing so initialize
    // energy scale for the current element (all level energies are stored relative to
    // the ground level of the neutral ion)
    const auto atomicnumber = globals::elements[element].anumber;
    double energyoffset_ev = 0.;
    double ionpot_ev = 0.;
    const auto nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      const int ionstage = globals::elements[element].lowest_ionstage + ion;
      // calculate the current levels ground level energy
      if (ionpot_ev < 0) {
        fatal_crash("adata.txt gives the negative ionisation potential {:g} eV for Z={} ionstage {}", ionpot_ev,
                    atomicnumber, ionstage - 1);
      }
      energyoffset_ev += ionpot_ev;

      // read information for the elements next ionstage
      int adata_Z_in = -1;
      int adata_ionstage_in = -1;
      int nlevels_in_file = 0;

      while (adata_Z_in != atomicnumber || adata_ionstage_in != ionstage) {
        // skip over this ion block
        if (adata_Z_in == atomicnumber) {
          printlnlog("increasing energyoffset by ionpot {:g}", ionpot_ev);
          energyoffset_ev += ionpot_ev;
        }
        for (int i = 0; i < nlevels_in_file; i++) {
          if (!get_noncommentline(adata, line)) {
            fatal_crash("adata.txt ends after {} of the {} levels of Z={} ionstage {}", i, nlevels_in_file, adata_Z_in,
                        adata_ionstage_in);
          }
        }

        if (!get_noncommentline(adata, line)) {
          fatal_crash(
              "adata.txt ends before the ion Z={} ionstage {} of compositiondata.txt. The file must give the ions in "
              "the "
              "order of compositiondata.txt.",
              atomicnumber, ionstage);
        }
        ssline.clear();
        ssline.str(line);
        if (!(ssline >> adata_Z_in >> adata_ionstage_in >> nlevels_in_file >> ionpot_ev)) {
          fatal_crash("adata.txt has an unreadable ion header line '{}'", line);
        }
      }

      printlnlog("adata.txt: Z {} ionstage {} nlevels_in_file {}", adata_Z_in, adata_ionstage_in, nlevels_in_file);

      // optionally limit the top ion to one level and no transitions
      const int nlevelslimit = (SINGLE_LEVEL_TOP_ION && ion == (nions - 1)) ? 1 : nlevelsmax_readin[element];
      const int nlevelskept = (nlevelslimit < 0) ? nlevels_in_file : std::min(nlevelslimit, nlevels_in_file);

      if (nlevels_in_file > nlevelskept) {
        printlnlog("[info] read_levels_and_transitions: reduce number of levels from {} to {} for Z {:2} ionstage {}",
                   nlevels_in_file, nlevelskept, adata_Z_in, adata_ionstage_in);
      }
      if (nlevelskept <= 0) {
        fatal_crash(
            "Z={} ionstage {} has {} levels in adata.txt and keeps {} levels, but an ion needs at least one level. "
            "compositiondata.txt gives the maximum count of levels of each element",
            atomicnumber, ionstage, nlevels_in_file, nlevelskept);
      }

      // read the data for the levels and set up the list of possible transitions for each level
      // store the ion data and then read its levels
      globals::elements[element].ions[ion] = {
          .nlevels = nlevelskept,
          .allnltelevelsindexstart = -1,
          .nlevels_ionising = 0,
          .maxrecombininglevel = -1,
          .nlevels_groundterm = -1,
          .uniquelevelindexstart = uniquelevelindex,
          .groundcontindex = -1,
          .ionpot = ionpot_ev * EV,
      };

      assert_always(std::ssize(temp_alllevels) == uniquelevelindex);

      read_ion_levels(adata, element, ion, nions, nlevels_in_file, nlevelskept, energyoffset_ev, ionpot_ev,
                      temp_alllevels);
      uniquelevelindex += get_nlevels(element, ion);

      // and proceed through the transitionlist till we match this ionstage (if it was not the neutral one)
      int transdata_Z_in = -1;
      int transdata_ionstage_in = -1;
      int ion_transition_count_in_file = 0;
      while (transdata_Z_in != atomicnumber || transdata_ionstage_in != ionstage) {
        // skip over table
        for (int i = 0; i < ion_transition_count_in_file; i++) {
          if (!getline(ftransitiondata, line)) {
            fatal_crash("transitiondata.txt ends after {} of the {} transitions of Z={} ionstage {}", i,
                        ion_transition_count_in_file, transdata_Z_in, transdata_ionstage_in);
          }
        }
        // get_noncommentline to skip over blank lines
        if (!get_noncommentline(ftransitiondata, line)) {
          fatal_crash(
              "transitiondata.txt ends before the ion Z={} ionstage {} of compositiondata.txt. The file must give the "
              "ions "
              "in the order of compositiondata.txt.",
              atomicnumber, ionstage);
        }
        ssline.clear();
        ssline.str(line);
        if (!(ssline >> transdata_Z_in >> transdata_ionstage_in >> ion_transition_count_in_file)) {
          fatal_crash("transitiondata.txt has an unreadable ion header line '{}'", line);
        }
      }

      printlnlog("transitiondata.txt: Z {} ionstage {} tottransitions {}", transdata_Z_in, transdata_ionstage_in,
                 ion_transition_count_in_file);
      if (ion_transition_count_in_file < 0) {
        fatal_crash("transitiondata.txt gives the negative transition count {} for Z={} ionstage {}",
                    ion_transition_count_in_file, atomicnumber, ionstage);
      }

      // load transition table for the current ion to temporary memory
      if (nlevelskept <= 1) {
        // we will not read in any transitions, just skip past these lines in the file
        for (int i = 0; i < ion_transition_count_in_file; i++) {
          if (!getline(ftransitiondata, line)) {
            fatal_crash("transitiondata.txt ends after {} of the {} transitions of Z={} ionstage {}", i,
                        ion_transition_count_in_file, atomicnumber, ionstage);
          }
        }
      } else {
        // first nlevels_requiretransitions levels will be fully connected with higher levels
        // by addition of forbidden collisional transitions for any missing transitions
        const int nlevels_requiretransitions =
            std::min(nlevelskept, NLEVELS_ADD_MISSING_COLLISIONAL_TRANSITIONS(atomicnumber, adata_ionstage_in));

        read_ion_transitions(ftransitiondata, ion_transition_count_in_file, iontransitiontable,
                             nlevels_requiretransitions, nlevelskept, atomicnumber, ionstage, nlevels_in_file);
        add_transitions_to_unsorted_linelist(element, ion, iontransitiontable, temp_linelist, temp_alltranslist,
                                             temp_alllevels);
      }
    }
  }
}

// sort the temporary linelist by descending frequency
void sort_temp_linelist(std::vector<TempLineTransitionInput>& temp_linelist) {
  if (globals::rank_in_node == 0) {
    assert_always(globals::nlines == std::ssize(temp_linelist));
    temp_linelist.shrink_to_fit();

    // sort the linelist by frequency descending. The (element, ion, lower, upper) key is unique, because
    // add_transitions_to_unsorted_linelist() merges the duplicate transitions of an ion.
    std::SORT_OR_STABLE_SORT(temp_linelist.begin(), temp_linelist.end(), [](const auto& a, const auto& b) {
      if (a.nu != b.nu) {
        return a.nu > b.nu;
      }
      return std::tie(a.elementindex, a.ionindex, a.lowerlevelindex, a.upperlevelindex) <
             std::tie(b.elementindex, b.ionindex, b.lowerlevelindex, b.upperlevelindex);
    });
  }
}

// copy the level data into node-shared memory arrays (globals::alllevels), freeing the local copy
void create_shared_levellist(std::vector<TempEnergyLevel>& temp_alllevels) {
  ptrdiff_t nlevels = std::ssize(temp_alllevels);
  MPI_Bcast_safe(nlevels, 0, globals::mpi_comm_node);

  auto alllevels_alltrans_startdown = MPI_shared_array<int>(nlevels);
  auto alllevels_ndowntrans = MPI_shared_array<int>(nlevels);
  auto alllevels_nuptrans = MPI_shared_array<int>(nlevels);
  auto alllevels_epsilon = MPI_shared_array<double>(nlevels);
  auto alllevels_statweight = MPI_shared_array<float>(nlevels);
  auto alllevels_matransblock_start = MPI_shared_array<int>(nlevels);
  // the remaining alllevels members are built and published by read_autoion_data(), read_phixs_data(),
  // and setup_phixs_list()
  if (globals::rank_in_node == 0) {
    int chtransindex = 0;
    for (auto i = 0ZU; i < temp_alllevels.size(); i++) {
      alllevels_alltrans_startdown[i] = temp_alllevels[i].alltrans_startdown;
      alllevels_ndowntrans[i] = temp_alllevels[i].ndowntrans;
      alllevels_nuptrans[i] = temp_alllevels[i].nuptrans;
      alllevels_epsilon[i] = temp_alllevels[i].epsilon;
      alllevels_statweight[i] = temp_alllevels[i].stat_weight;
      alllevels_matransblock_start[i] = chtransindex;
      chtransindex += ((2 * alllevels_ndowntrans[i]) + alllevels_nuptrans[i]);
    }
  }
  MPI_Barrier_node();
  globals::alllevels.alltrans_startdown = std::move(alllevels_alltrans_startdown);
  globals::alllevels.ndowntrans = std::move(alllevels_ndowntrans);
  globals::alllevels.nuptrans = std::move(alllevels_nuptrans);
  globals::alllevels.epsilon = std::move(alllevels_epsilon);
  globals::alllevels.statweight = std::move(alllevels_statweight);
  globals::alllevels.matransblock_start = std::move(alllevels_matransblock_start);
  temp_alllevels.clear();
  temp_alllevels.shrink_to_fit();
}

// copy the transition data into node-shared memory arrays (globals::alltrans), freeing the
// local copy, and point every up and down transition at its index in the frequency-sorted
// linelist. Requires globals::alllevels and globals::linelist to have been created already.
void create_shared_alltranslist(std::vector<TempAllTransInput>& temp_alltranslist) {
  const int updowntranscount = []() -> int {
    const int downtranscount = std::ranges::fold_left(globals::alllevels.ndowntrans, 0, std::plus<>{});
    const int uptranscount = std::ranges::fold_left(globals::alllevels.nuptrans, 0, std::plus<>{});

    printlnlog("total uptrans {}", uptranscount);
    printlnlog("total downtrans {}", downtranscount);
    return downtranscount + uptranscount;
  }();
  printlnlog("[info] mem_usage: transition lists occupy {:.3f} MB (node shared memory)",
             updowntranscount * ((2 * sizeof(int)) + (3 * sizeof(float)) + sizeof(bool)) / 1024. / 1024.);

  MPI_Barrier_node();

  auto alltrans_lineindex = MPI_shared_array<int>(updowntranscount);
  auto alltrans_targetlevelindex = MPI_shared_array<int>(updowntranscount);
  auto alltrans_einstein_A = MPI_shared_array<float>(updowntranscount);
  auto alltrans_coll_str = MPI_shared_array<float>(updowntranscount);
  auto alltrans_osc_strength = MPI_shared_array<float>(updowntranscount);
  auto alltrans_forbidden = MPI_shared_array<bool>(updowntranscount);

  if (globals::rank_in_node == 0) {
    assert_always(std::ssize(temp_alltranslist) == updowntranscount);
    for (int t = 0; t < updowntranscount; t++) {
      alltrans_targetlevelindex[t] = temp_alltranslist[t].targetlevelindex;
      alltrans_einstein_A[t] = temp_alltranslist[t].einstein_A;
      alltrans_coll_str[t] = temp_alltranslist[t].coll_str;
      alltrans_osc_strength[t] = temp_alltranslist[t].osc_strength;
      alltrans_forbidden[t] = temp_alltranslist[t].forbidden;
    }
  }
  temp_alltranslist.clear();
  temp_alltranslist.shrink_to_fit();

  globals::alltrans.targetlevelindex = std::move(alltrans_targetlevelindex);
  globals::alltrans.einstein_A = std::move(alltrans_einstein_A);
  globals::alltrans.coll_str = std::move(alltrans_coll_str);
  globals::alltrans.osc_strength = std::move(alltrans_osc_strength);
  globals::alltrans.forbidden = std::move(alltrans_forbidden);

  // make sure that all ranks can see the filled transition arrays before the striped loop below
  MPI_Barrier_node();

  printlog("establishing connection between transitions and sorted linelist...");

  const auto time_start_establish_linelist_connections = std::chrono::steady_clock::now();

  // every transition entry belongs to exactly one line (one down and one up entry per line), so
  // the loop below writes every element of alltrans_lineindex
  assert_always(updowntranscount == 2 * globals::nlines);

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic)
#endif
  for (int lineindex = 0; lineindex < globals::nlines; lineindex++) {
    if (lineindex % globals::node_nprocs != globals::rank_in_node) {
      continue;
    }

    const int element = globals::linelist.elementindex[lineindex];
    const int ion = globals::linelist.ionindex[lineindex];
    const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
    const int upper_uniquelevelindex = globals::linelist.uniquelevelindex_upper[lineindex];
    const auto lower_uniquelevelindex = globals::linelist.uniquelevelindex_lower[lineindex];
    const auto upperlevel = upper_uniquelevelindex - ionuniquelevelindexstart;
    const auto lowerlevel = lower_uniquelevelindex - ionuniquelevelindexstart;

    // there is exactly one transition per pair of levels, and each level's down and up transition target lists
    // are sorted in ascending order (add_transitions_to_unsorted_linelist fills them by iterating the transition
    // table in (lower, upper) order), so the matching entries can be found by binary search

    const auto alltrans_startdown = get_alltrans_startdown(upper_uniquelevelindex);
    const auto ndowntrans = get_ndowntrans(upper_uniquelevelindex);
    const auto downtargets = globals::alltrans.targetlevelindex.subspan(alltrans_startdown, ndowntrans);
    const auto downit = std::ranges::lower_bound(downtargets, lowerlevel);
    assert_always(downit != downtargets.end() && *downit == lowerlevel);
    const auto downtransid = alltrans_startdown + static_cast<int>(downit - downtargets.begin());
    alltrans_lineindex[downtransid] = lineindex;

    const auto alltrans_startup = get_alltrans_startup(lower_uniquelevelindex);
    const auto nuptrans = get_nuptrans(lower_uniquelevelindex);
    const auto uptargets = globals::alltrans.targetlevelindex.subspan(alltrans_startup, nuptrans);
    const auto upit = std::ranges::lower_bound(uptargets, upperlevel);
    assert_always(upit != uptargets.end() && *upit == upperlevel);
    const auto uptransid = alltrans_startup + static_cast<int>(upit - uptargets.begin());
    alltrans_lineindex[uptransid] = lineindex;
  }
  globals::alltrans.lineindex = std::move(alltrans_lineindex);

  const auto establish_linelist_connections_duration =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - time_start_establish_linelist_connections)
          .count();
  printlnlog(" (took {:.1f} seconds)", establish_linelist_connections_duration);
  MPI_Barrier_node();
}

// copy the line data into node-shared memory arrays (globals::linelist), calculating the
// Einstein B coefficients, and free the local copy
void create_shared_linelist(std::vector<TempLineTransitionInput>& temp_linelist) {
  auto linelist_nu = MPI_shared_array<double>(globals::nlines);
  auto linelist_elementindex = MPI_shared_array<int>(globals::nlines);
  auto linelist_ionindex = MPI_shared_array<int>(globals::nlines);
  auto linelist_uniquelevelindex_lower = MPI_shared_array<int>(globals::nlines);
  auto linelist_uniquelevelindex_upper = MPI_shared_array<int>(globals::nlines);
  auto linelist_B_ul = MPI_shared_array<float>(globals::nlines);
  auto linelist_B_lu = MPI_shared_array<float>(globals::nlines);

  if (globals::rank_in_node == 0) {
    assert_always(std::ssize(temp_linelist) == globals::nlines);
    for (int t = 0; t < globals::nlines; t++) {
      linelist_nu[t] = temp_linelist[t].nu;
      linelist_elementindex[t] = temp_linelist[t].elementindex;
      linelist_ionindex[t] = temp_linelist[t].ionindex;

      const auto ionuniquelevelindexstart =
          get_ionuniquelevelindexstart(temp_linelist[t].elementindex, temp_linelist[t].ionindex);
      const int uniquelevelindex_lower = ionuniquelevelindexstart + temp_linelist[t].lowerlevelindex;
      const int uniquelevelindex_upper = ionuniquelevelindexstart + temp_linelist[t].upperlevelindex;
      linelist_uniquelevelindex_lower[t] = uniquelevelindex_lower;
      linelist_uniquelevelindex_upper[t] = uniquelevelindex_upper;

      const double B_ul = CLIGHTSQUAREDOVERTWOH / pow3(temp_linelist[t].nu) * temp_linelist[t].einstein_A;
      const auto f_B_ul = static_cast<float>(B_ul);
      assert_always(std::isfinite(f_B_ul));
      linelist_B_ul[t] = f_B_ul;

      const double B_lu = stat_weight(uniquelevelindex_upper) / stat_weight(uniquelevelindex_lower) * B_ul;
      const auto f_B_lu = static_cast<float>(B_lu);
      assert_always(std::isfinite(f_B_lu));
      linelist_B_lu[t] = f_B_lu;
    }
  }
  temp_linelist.clear();
  temp_linelist.shrink_to_fit();
  MPI_Barrier_node();

  globals::linelist.nu = std::move(linelist_nu);
  globals::linelist.elementindex = std::move(linelist_elementindex);
  globals::linelist.ionindex = std::move(linelist_ionindex);
  globals::linelist.uniquelevelindex_lower = std::move(linelist_uniquelevelindex_lower);
  globals::linelist.uniquelevelindex_upper = std::move(linelist_uniquelevelindex_upper);
  globals::linelist.B_ul = std::move(linelist_B_ul);
  globals::linelist.B_lu = std::move(linelist_B_lu);

  const double linelist_mem_MB =
      ((globals::nlines * sizeof(double))  // nu
       + (globals::nlines * sizeof(int) * 4)  // elementindex, ionindex, uniquelevelindex_lower, uniquelevelindex_upper
       + (globals::nlines * sizeof(float) * 2)  // B_ul, B_lu
       ) /
      1024. / 1024;

  printlnlog("[info] mem_usage: linelist occupies {:.3f} MB (node shared memory)", linelist_mem_MB);
}

// read the atomic data of each included ion: the composition (compositiondata.txt), the levels and the transitions
// (adata.txt, transitiondata.txt), the autoionisation data (autoion.txt), and the photoionisation cross-sections
// (phixsdata.txt, phixsdata_v2.txt, or both). The function also makes the global lists of the levels and the lines.
void read_atomicdata_files() {
  const auto nlevelsmax_readin = read_compositiondata();

  printlnlog("SINGLE_LEVEL_TOP_ION: {}", SINGLE_LEVEL_TOP_ION ? "true" : "false");

  std::vector<TempEnergyLevel> temp_alllevels;
  std::vector<TempLineTransitionInput> temp_linelist;
  std::vector<TempAllTransInput> temp_alltranslist;

  if (globals::rank_in_node == 0) {
    temp_linelist.reserve(1U << 22U);  // reserve initial space for 4 million lines to avoid too many reallocations
    temp_alltranslist.reserve(1U << 22U);
    read_levels_and_transitions(temp_alllevels, temp_linelist, temp_alltranslist, nlevelsmax_readin);
  }
  MPI_Barrier_node();

  // only the node leaders read adata.txt, so the other ranks get the detected ground state index by broadcast
  MPI_Bcast_safe(groundstate_index_in, 0, globals::mpi_comm_node);
  assert_always(groundstate_index_in == 0 || groundstate_index_in == 1);

  update_includedionslevels_maxnions();

  MPI_Bcast_safe(globals::nlines, 0, globals::mpi_comm_node);
  printlnlog("nlines {}", globals::nlines);

  sort_temp_linelist(temp_linelist);

  // create a shared level list and copy data across, freeing the local copy
  create_shared_levellist(temp_alllevels);

  // create a linelist shared on node and then copy data across, freeing the local copy
  create_shared_linelist(temp_linelist);

  // create the shared transitions list and point each transition at the sorted linelist
  create_shared_alltranslist(temp_alltranslist);

  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      globals::elements[element].ions[ion].nlevels_groundterm = calculate_nlevels_groundterm(element, ion);
    }
  }

  read_autoion_data();
  read_phixs_data();
  setup_phixs_list();
}

void write_bflist_file() {
  reserve_resize(globals::bflist, globals::nbfcontinua);

  int i = 0;
  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      const int nlevels = get_nlevels_ionising(element, ion);
      for (int level = 0; level < nlevels; level++) {
        const auto nphixstargets = get_nphixstargets(element, ion, level);
        for (int phixstargetindex = 0; phixstargetindex < nphixstargets; phixstargetindex++) {
          globals::bflist[i].elementindex = element;
          globals::bflist[i].ionindex = ion;
          globals::bflist[i].levelindex = level;
          globals::bflist[i].phixstargetindex = phixstargetindex;

          const int et = -1 - i;

          // the position in bflist and the emission type of the continuum must agree, because
          // get_bflistindex_from_emtype_continuum() decodes an emission type back into a bflist index
          const int et_oflevel = get_emtype_continuum(element, ion, level, phixstargetindex);
          if (et != et_oflevel) {
            fatal_crash(
                "write_bflist_file: Z={} ionstage {} level {} target {} has the emission type {}, but position {} in "
                "bflist gives the emission type {}",
                get_atomicnumber(element), get_ionstage(element, ion), level, phixstargetindex, et_oflevel, i, et);
          }

          // check the we don't overload the same packet emission type numbers
          // as the special values for free-free scattering and not set
          assert_always(et != EMTYPE_NOTSET);
          assert_always(et != EMTYPE_FREEFREE);
          i++;
        }
      }
    }
  }
  assert_always(i == globals::nbfcontinua);

  if (globals::my_rank == 0) {
    auto bflist_file = open_output_file("bflist.out");
    std::println(bflist_file, "{}", globals::nbfcontinua);
    for (i = 0; i < globals::nbfcontinua; i++) {
      const int element = globals::bflist[i].elementindex;
      const int ion = globals::bflist[i].ionindex;
      const int level = globals::bflist[i].levelindex;
      const int phixstargetindex = globals::bflist[i].phixstargetindex;
      const int upperionlevel = get_phixsupperlevel(element, ion, level, phixstargetindex);
      std::println(bflist_file, "{} {} {} {} {}", i, element, ion, level, upperionlevel);
    }
    bflist_file.close();
    assert_always(!bflist_file.fail());  // e.g. a full disk
  }
}

void setup_nlte_levels() {
  globals::total_nlte_levels = 0;
  int n_super_levels = 0;

  for (int element = 0; element < get_nelements(); element++) {
    globals::elements[element].has_nlte_levels = elem_has_nlte_levels_search(element);
  }

  for (int element = 0; element < get_nelements(); element++) {
    if (elem_has_nlte_levels(element)) {
      const int nions = get_nions(element);
      for (int ion = 0; ion < nions; ion++) {
        globals::elements[element].ions[ion].allnltelevelsindexstart = globals::total_nlte_levels;
        const int nlevels = get_nlevels(element, ion);
        int nlevels_excited_nlte = 0;
        bool found_lte_only_level = false;
        for (int level = 1; level < nlevels; level++) {
          if (is_nlte(element, ion, level)) {
            nlevels_excited_nlte++;
            globals::total_nlte_levels++;
            assert_always(found_lte_only_level == false);  // NLTE levels must be consecutive
          } else {
            found_lte_only_level = true;
          }
        }
        globals::elements[element].ions[ion].nlevels_excited_nlte = nlevels_excited_nlte;
        if (nlevels_excited_nlte == 0 && nlevels > 1) {
          fatal_crash(
              "Z={} ionstage {} has {} levels but ION_NLEVELS_EXCITED_NLTE gives 0. An ion of an element with NLTE "
              "levels needs at least one excited NLTE level.",
              get_atomicnumber(element), get_ionstage(element, ion), nlevels);
        }

        // use the same definition as ion_has_superlevel(): autoionising levels get their own
        // NLTE-solver slots, so they must not count towards needing a superlevel
        const bool has_superlevel = ion_has_superlevel(element, ion);
        if (has_superlevel) {
          // If there are more levels that the ground state + the number of NLTE levels then we need an extra
          // slot to store data for the "superlevel", which is a representation of all the other levels that
          // are not treated in detail.
          globals::total_nlte_levels++;
          n_super_levels++;
        }

        printlnlog("[info]  element {:2} Z={:2} ionstage {:2} has {:5} NLTE excited levels{}. Starting at index {}",
                   element, get_atomicnumber(element), get_ionstage(element, ion),
                   get_nlevels_excited_nlte(element, ion), has_superlevel ? " plus a superlevel" : "",
                   get_allnltelevelsindexstart(element, ion));
      }
    }
  }

  printlnlog("[info] Total NLTE levels: {}, of which {} are superlevels", globals::total_nlte_levels, n_super_levels);
}

// The name of the file with the run-time parameters. This is input-newrun.toml if the model folder has that file and
// istream_required() cannot find input.toml, e.g. after a cleanup of the model folder. inputfile_exists() searches the
// same folders and the same plain and compressed forms as istream_required(), e.g. data/input.toml.zst. Otherwise an
// input.toml that only the reader finds starts a new simulation, which removes the files of the previous simulation.
// An input.txt can hold the state of a simulation of an older version, so it stops the run before input-newrun.toml
// starts a new simulation.
auto get_parameterfile_name() -> std::string_view {
  const std::filesystem::path modelfolder{globals::path_to_modelfolder};
  if (inputfile_exists("input.toml")) {
    return "input.toml";
  }
  const bool has_input_txt = inputfile_exists("input.txt");
  if (!has_input_txt && std::filesystem::exists(modelfolder / "input-newrun.toml")) {
    return "input-newrun.toml";
  }
  if (has_input_txt || std::filesystem::exists(modelfolder / "input-newrun.txt")) {
    fatal_crash(
        "The model folder has {} and no input.toml. That file gives each value by the number of its line. This "
        "version reads only input.toml, which gives each value by a key. Make input.toml with "
        "artis/scripts/convert_input_txt.py",
        has_input_txt ? "input.txt" : "input-newrun.txt");
  }
  // istream_required() stops the run and names the folders of its search
  return "input.toml";
}

}  // anonymous namespace

// Get the start timestep of this job and the continue flag before the log files open, because the start timestep
// gives the name of the job folder.
auto read_start_timestep_and_continue_flag() -> std::pair<int, bool> {
  int timestep_initial = 0;
  int continue_flag = 0;
  if (globals::my_rank == 0) {
    const auto filename = get_parameterfile_name();
    const auto parameters = read_input_parameters(filename);
    // an invalid range must stop the run before a new simulation removes files
    check_timestep_range(filename, parameters.num_timesteps, parameters.timestep_start, parameters.timestep_finish);
    timestep_initial = parameters.timestep_start;
    continue_flag = parameters.continue_from_saved ? 1 : 0;
  }
  MPI_Bcast_safe(timestep_initial, 0, MPI_COMM_WORLD);
  MPI_Bcast_safe(continue_flag, 0, MPI_COMM_WORLD);
  return {timestep_initial, continue_flag == 1 && timestep_initial > 0};
}

// read the run-time parameters from input.toml
void read_parameterfile(std::span<Packet> packets) {
  // A new run writes a copy of input.toml to input-newrun.toml. If input.toml is missing, for example after
  // a cleanup of the model folder, restore it from that copy so that the run can start again without manual steps.
  // An input check changes no file of the model folder, so it reads input-newrun.toml.
  if (globals::my_rank == 0 && globals::path_to_modelfolder.empty() && get_parameterfile_name() != "input.toml") {
    printlog("input.toml is missing. Restoring input.toml from input-newrun.toml...");
    std::error_code ec;
    std::filesystem::copy_file("input-newrun.toml", "input.toml", ec);
    if (ec) {
      fatal_crash("failed to copy input-newrun.toml to input.toml: {}", ec.message());
    }
    printlnlog("done");
  }
  // rank 0 creates input.toml before the other ranks open it
  MPI_Barrier_allranks();

  const auto filename = get_parameterfile_name();
  const auto parameters = read_input_parameters(filename);

  auto random_seed = parameters.random_seed;

  if (random_seed > 0) {
    printlnlog("{} specified random number seed is {}", filename, random_seed);
  } else {
#if defined REPRODUCIBLE && REPRODUCIBLE
    fatal_crash("REPRODUCIBLE mode requires a positive random_seed in {} (found {})", filename, random_seed);
#endif
    // half of the range keeps the sum with the rank offset below inside the 32-bit range of the seed
    random_seed = get_rng_random_seed() / 2;
    // broadcast randomly-generated seed from rank 0 to all ranks
    MPI_Bcast_safe(random_seed, 0, MPI_COMM_WORLD);
    printlnlog("randomly-generated random number seed is {}", random_seed);
  }

  if (!packets.empty()) {
#ifdef GPU_ON
    // Give every packet its own independently-seeded generator. Each rank starts at the index of its
    // first packet in the NUM_PACKETS of all ranks, so that the seed ranges do not overlap. get_max_threads() is one
    // for a GPU build, so spacing the ranks by 13 as the host generator below does would leave
    // neighbouring ranks sharing all but 13 of their seeds, and two packets given the same seed
    // follow identical histories because the grid state that they see is rank-invariant.
    const auto [firstpktindex_thisrank, npkts_thisrank] =
        get_range_chunk(NUM_PACKETS, globals::nprocs, globals::my_rank);
    assert_always(std::ssize(packets) <= npkts_thisrank);
    const auto rank_seed_base =
        static_cast<std::uint64_t>(random_seed) + static_cast<std::uint64_t>(firstpktindex_thisrank);
    for (auto packetnumber = 0ZU; packetnumber < std::size(packets); packetnumber++) {
      get_rngstate(packets[packetnumber]).seed64(rank_seed_base + packetnumber);
    }
    printlnlog("rank {}: packet rngseeds start at {}", globals::my_rank, rank_seed_base);
#else
    // For MPI parallelisation, the random seed is changed based on the rank of the process.
    // This runs on the main thread only; OpenMP/stdpar worker threads get their own randomly-seeded
    // thread_local generators on first use (see get_rngstate()), so multi-threaded runs are not
    // reproducible (they also accumulate to shared memory in a non-deterministic order)
    const auto rank_seed_step = std::int64_t{13} * get_max_threads();
    const auto rank_seed_offset = rank_seed_step * globals::my_rank;
    // the generator takes a 32-bit seed, so a larger seed stops the run instead of a silent truncation. The first test
    // keeps the sum inside the range of its type
    if (!std::in_range<std::uint32_t>(random_seed) || !std::in_range<std::uint32_t>(random_seed + rank_seed_offset)) {
      fatal_crash(
          "the random_seed {} of {} plus the offset {} of rank {} is outside the 32-bit range of the generator. Give a "
          "smaller seed",
          random_seed, filename, rank_seed_offset, globals::my_rank);
    }
    const auto seed_with_distinct_rank_rngstates =
        get_seed_with_distinct_rank_rngstates(random_seed, rank_seed_step, globals::nprocs);
    if (!seed_with_distinct_rank_rngstates.has_value()) {
      printlnlog(
          "[warning] the search found no seed that gives each rank a different generator state. sn3d keeps the seed {}",
          random_seed);
    } else if (*seed_with_distinct_rank_rngstates != random_seed) {
      printlnlog("the seed {} gives two ranks the same generator state, so sn3d uses the seed {}", random_seed,
                 *seed_with_distinct_rank_rngstates);
    }
    const auto rngseed = seed_with_distinct_rank_rngstates.value_or(random_seed) + rank_seed_offset;
    get_rngstate().seed(static_cast<std::uint32_t>(rngseed));
    for (int n = 0; n < 100; n++) {
      rng_uniform(get_rngstate());
    }
    printlnlog("rank {}: main thread has rngseed {}", globals::my_rank, rngseed);
#endif
  }

  globals::ntimesteps = parameters.num_timesteps;
  globals::timestep_initial = parameters.timestep_start;
  globals::timestep_finish = parameters.timestep_finish;
  check_timestep_range(filename, globals::ntimesteps, globals::timestep_initial, globals::timestep_finish);
  printlnlog("input: timestep_start {} timestep_finish {}", globals::timestep_initial, globals::timestep_finish);
  if (globals::timestep_finish < globals::ntimesteps) {
    printlnlog(
        "input: note that the simulation will stop after timestep {}, before the final timestep {}. Restarts advance "
        "the start timestep but never timestep_finish, so continuing past it will require editing input.toml",
        globals::timestep_finish - 1, globals::ntimesteps - 1);
  }

  if (parameters.time_start_days <= 0 || parameters.time_start_days >= parameters.time_end_days) {
    fatal_crash(
        "{} gives time_start_days {:g} and time_end_days {:g}, but they must obey 0 < time_start_days < time_end_days",
        filename, parameters.time_start_days, parameters.time_end_days);
  }
  globals::tmin = parameters.time_start_days * DAY;
  globals::tmax = parameters.time_end_days * DAY;

  // a run from timestep zero cannot resume from a saved point (the same rule as read_start_timestep_and_continue_flag)
  globals::simulation_continued_from_saved = (parameters.continue_from_saved && globals::timestep_initial > 0);
  if (globals::simulation_continued_from_saved) {
    printlnlog("input: resuming simulation from saved point");
  } else {
    printlnlog("input: starting a new simulation");
  }

  // Sets the number of initial LTE timesteps for NLTE runs
  globals::num_lte_timesteps = parameters.num_lte_timesteps;
  if constexpr (MULTIBIN_RADFIELD_FIRST_TIMESTEP.has_value()) {
    // the bins are fitted only after the LTE timesteps, and radfield() reads them from this timestep
    if (globals::num_lte_timesteps > *MULTIBIN_RADFIELD_FIRST_TIMESTEP) {
      fatal_crash(
          "{} gives num_lte_timesteps {}, but the multibin radiation field needs num_lte_timesteps <= "
          "MULTIBIN_RADFIELD_FIRST_TIMESTEP = {}",
          filename, globals::num_lte_timesteps, *MULTIBIN_RADFIELD_FIRST_TIMESTEP);
    }
  }
  if constexpr (RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY.value_or(0.F) > 0.F) {
    // the thermal balance of a later timestep has no term for the line thermalisation of this option.
    // exspec gives no packets and solves no thermal balance
    if (!packets.empty() && globals::num_lte_timesteps < globals::ntimesteps) {
      fatal_crash(
          "{} gives num_lte_timesteps {} and num_timesteps {}, but a nonzero "
          "RPKT_BOUNDBOUND_THERMALISATION_PROBABILITY needs num_lte_timesteps >= num_timesteps",
          filename, globals::num_lte_timesteps, globals::ntimesteps);
    }
  }
  printlnlog("input: doing the first {} timesteps in LTE", globals::num_lte_timesteps);

  if constexpr (NT_SCHEME == NonThermalScheme::NT_SPENCERFANO) {
    printlnlog("NT_SCHEME is NT_SPENCERFANO: non-thermal ionisation uses a Spencer-Fano solution in this run.");
  } else if constexpr (NT_SCHEME == NonThermalScheme::NT_AXELRODAPPROX) {
    printlnlog(
        "NT_SCHEME is NT_AXELRODAPPROX: non-thermal ionisation uses the work function approximation in this run.");
  } else {
    printlnlog("NT_SCHEME is NT_OFF: this run has no non-thermal ionisation.");
  }

  if constexpr (USE_LUT_PHOTOION) {
    printlnlog("Corrphotoioncoeff is calculated from LTE values and corrphotoionrenorm estimator.");
  } else {
    printlnlog(
        "Corrphotoioncoeff is calculated from the radiation field at each timestep in each modelgrid cell (no LUT).");
  }

  if constexpr (BFHEATING_USE_DEPARTURE_RATIO_AND_TE_NOT_LTE_TR) {
    if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
      printlnlog(
          "bfheating coefficients are calculated from the radiation field with the stimulated recombination factor "
          "of the cell departure ratio and T_e, and renormalised with bfheatingestimator.");
    } else {
      printlnlog(
          "bfheating coefficients are calculated from the radiation field with the stimulated recombination factor "
          "of the cell departure ratio and T_e, without bfheatingestimator.");
    }
  } else if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
    printlnlog("bfheating coefficients are calculated from LTE values and bfheatingestimator.");
  } else {
    printlnlog("bfheating coefficients are calculated directly from the radiation field without bfheatingestimator.");
  }

  // Set up initial grey approximation?
  globals::optical_depth_is_thick = parameters.grey_optical_depth_threshold;
  globals::num_grey_timesteps = parameters.num_grey_timesteps;
  printlnlog(
      "input: cells with a radial grey optical depth to the outer boundary >= {:g} are treated in grey "
      "approximation for the first {} timesteps",
      globals::optical_depth_is_thick, globals::num_grey_timesteps);

  globals::nprocs_exspec = parameters.num_packet_files;
}

// Write input.toml again. For nts >= 0, timestep_start and continue_from_saved make the next job continue at timestep
// nts. For nts < 0, a new simulation sets num_packet_files and also writes the copy input-newrun.toml. Each other line
// stays as it is.
void update_parameterfile(const int nts) {
  assert_always(globals::my_rank == 0);
  if (nts >= 0) {
    printlog("Update input.toml for restart at timestep {}...", nts);
  } else {
    printlog("Write input.toml again with the number of packet files, and copy it to input-newrun.toml...");
  }

  const auto filename = get_parameterfile_name();
  auto file = istream_required(filename);

  auto fileout = open_uncompressed_output_file("input.toml.tmp");

  std::string line;
  while (std::getline(file, line)) {
    const auto key = get_input_parameter_key(line);
    std::string new_value;
    if (nts >= 0 && key == "timestep_start") {
      new_value = std::format("{}", nts);
    } else if (nts >= 0 && key == "continue_from_saved") {
      new_value = "true";
    } else if (nts < 0 && key == "num_packet_files") {
      new_value = std::format("{}", globals::nprocs_exspec);
    }

    if (!new_value.empty()) {
      line = replace_toml_line_value(line, std::move(new_value));
    }

    std::println(fileout, "{}", line);
  }

  if (file.bad() || !file.eof()) {
    fatal_crash("Could not read {} for the parameter file update.", filename);
  }
  fileout.close();
  if (fileout.fail()) {
    fatal_crash("Could not write or close input.toml.tmp.");
  }

  // each rename is atomic, so a crash leaves no partial file, and a rank that still reads the old input.toml is safe
  std::error_code ec;
  if (nts < 0) {
    // keep a copy for the start of a new simulation
    std::filesystem::copy_file("input.toml.tmp", "input-newrun.toml.tmp",
                               std::filesystem::copy_options::overwrite_existing, ec);
    if (!ec) {
      std::filesystem::rename("input-newrun.toml.tmp", "input-newrun.toml", ec);
    }
    if (ec) {
      fatal_crash("Could not write input-newrun.toml: {}", ec.message());
    }
  }
  std::filesystem::rename("input.toml.tmp", "input.toml", ec);
  if (ec) {
    fatal_crash("Could not move input.toml.tmp to input.toml: {}", ec.message());
  }

  printlnlog("done");
}

void read_atomicdata() {
  read_atomicdata_files();

  kpkt::setup_coolinglist();

  // Printout some information about the read-in model atom

  int includedionisinglevels = 0;
  int includedboundboundtransitions = 0;
  int includedphotoiontransitions = 0;
  for (int element = 0; element < get_nelements(); element++) {
    printlnlog("[info]  element {} (Z={:2} {})", element, get_atomicnumber(element),
               decay::get_elname(get_atomicnumber(element)));
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      int ion_photoiontransitions = 0;
      int ion_bbtransitions = 0;
      for (int level = 0; level < get_nlevels(element, ion); level++) {
        ion_photoiontransitions += get_nphixstargets(element, ion, level);
        ion_bbtransitions += get_nuptrans(element, ion, level);
      }

      printlnlog(
          "[info]    ionstage {}: {:4} levels ({:4} ionising) {:7} lines {:6} bf transitions ("
          "epsilon_ground: {:7.2f} [eV])",
          get_ionstage(element, ion), get_nlevels(element, ion), get_nlevels_ionising(element, ion), ion_bbtransitions,
          ion_photoiontransitions, epsilon(element, ion, 0) / EV);

      includedionisinglevels += get_nlevels_ionising(element, ion);
      includedphotoiontransitions += ion_photoiontransitions;
      includedboundboundtransitions += ion_bbtransitions;
    }
  }
  assert_always(includedphotoiontransitions == globals::nbfcontinua);
  assert_always(globals::nlines == includedboundboundtransitions);

  printlnlog("[info]  in total {} ions, {} levels ({} ionising), {} lines, {} photoionisation transitions",
             get_includedions(), get_includedlevels(), includedionisinglevels, globals::nlines, globals::nbfcontinua);

  write_bflist_file();

  setup_nlte_levels();

  if constexpr (NT_SCHEME != NonThermalScheme::NT_OFF) {
    // An element without NLTE levels uses the photoionisation balance. With non-thermal ionisation, the balance
    // does not truncate the ion list, so each ion below the top ion needs a photoionisation table on some level.
    for (int element = 0; element < get_nelements(); element++) {
      if (elem_has_nlte_levels(element)) {
        continue;
      }
      for (int ion = 0; ion < get_nions(element) - 1; ion++) {
        const bool ion_has_phixs =
            std::ranges::any_of(std::views::iota(0, get_nlevels(element, ion)),
                                [element, ion](const int level) { return get_nphixstargets(element, ion, level) > 0; });
        if (!ion_has_phixs) {
          fatal_crash(
              "Z={} ionstage {} has no photoionisation table on any level, but it is below the top ion of an "
              "element without NLTE levels and non-thermal ionisation is on",
              get_atomicnumber(element), get_ionstage(element, ion));
        }
      }
    }
  }
}

// the hybrid timestep schemes need both values, and the other schemes need no value
static_assert(TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::LOGARITHMIC ||
                  TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::CONSTANT ||
                  (TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS.value_or(0.) > 0. &&
                   TIMESTEP_SIZE_TRANSITION_TIME_DAYS.value_or(0.) > 0.),
              "The hybrid timestep schemes need positive values of TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS "
              "and TIMESTEP_SIZE_TRANSITION_TIME_DAYS");
static_assert(TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::LOGARITHMIC_THEN_CONSTANT ||
                  TIMESTEP_SIZE_METHOD == TimeStepSizeMethod::CONSTANT_THEN_LOGARITHMIC ||
                  (!TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS.has_value() &&
                   !TIMESTEP_SIZE_TRANSITION_TIME_DAYS.has_value()),
              "TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS and TIMESTEP_SIZE_TRANSITION_TIME_DAYS need a hybrid timestep "
              "scheme");

auto calculate_timesteps(const TimeStepSizeMethod method, const double tmin, const double tmax, const int ntimesteps,
                         const std::optional<double> constant_max_width_days,
                         const std::optional<double> transition_time_days) -> std::vector<globals::TimeStep> {
  auto timesteps = std::vector<globals::TimeStep>(ntimesteps + 1);

  // fill nts_count timesteps from index nts_first with logarithmic spacing from t_start to t_end
  const auto fill_logarithmic = [&timesteps](const int nts_first, const int nts_count, const double t_start,
                                             const double t_end) {
    const double dlogt = (log(t_end) - log(t_start)) / nts_count;
    for (int n = 0; n < nts_count; n++) {
      auto& ts = timesteps[nts_first + n];
      ts.start = t_start * exp(n * dlogt);
      ts.mid = t_start * exp((n + 0.5) * dlogt);
      ts.width = (t_start * exp((n + 1) * dlogt)) - ts.start;
    }
  };

  // fill nts_count timesteps from index nts_first with the constant width dt from t_start
  const auto fill_constant = [&timesteps](const int nts_first, const int nts_count, const double t_start,
                                          const double dt) {
    for (int n = 0; n < nts_count; n++) {
      auto& ts = timesteps[nts_first + n];
      ts.start = t_start + (n * dt);
      ts.width = dt;
      ts.mid = ts.start + (0.5 * ts.width);
    }
  };

  switch (method) {
    case TimeStepSizeMethod::LOGARITHMIC: {
      fill_logarithmic(0, ntimesteps, tmin, tmax);
      break;
    }

    case TimeStepSizeMethod::CONSTANT: {
      fill_constant(0, ntimesteps, tmin, (tmax - tmin) / ntimesteps);
      break;
    }

    case TimeStepSizeMethod::LOGARITHMIC_THEN_CONSTANT: {
      assert_always(transition_time_days.has_value() && constant_max_width_days.has_value());
      const double t_transition = *transition_time_days * DAY;
      if (t_transition <= tmin || t_transition >= tmax) {
        fatal_crash(
            "TIMESTEP_SIZE_TRANSITION_TIME_DAYS is {:g} days, but it must be between tmin {:g} and tmax {:g} days",
            *transition_time_days, tmin / DAY, tmax / DAY);
      }
      const int nts_constant = ceil((tmax - t_transition) / (*constant_max_width_days * DAY));
      if (nts_constant <= 0 || nts_constant >= ntimesteps) {
        fatal_crash(
            "the constant timesteps from TIMESTEP_SIZE_TRANSITION_TIME_DAYS = {:g} to tmax {:g} days need {} of the {} "
            "timesteps, but the count must be above 0 and below the total. Increase num_timesteps in input.toml or "
            "TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS",
            *transition_time_days, tmax / DAY, nts_constant, ntimesteps);
      }
      const int nts_log = ntimesteps - nts_constant;
      // NOLINTBEGIN(readability-suspicious-call-argument)
      fill_logarithmic(0, nts_log, tmin, t_transition);
      fill_constant(nts_log, nts_constant, t_transition, (tmax - t_transition) / nts_constant);
      // NOLINTEND(readability-suspicious-call-argument)
      break;
    }

    case TimeStepSizeMethod::CONSTANT_THEN_LOGARITHMIC: {
      assert_always(transition_time_days.has_value() && constant_max_width_days.has_value());
      const double t_transition = *transition_time_days * DAY;
      if (t_transition <= tmin || t_transition >= tmax) {
        fatal_crash(
            "TIMESTEP_SIZE_TRANSITION_TIME_DAYS is {:g} days, but it must be between tmin {:g} and tmax {:g} days",
            *transition_time_days, tmin / DAY, tmax / DAY);
      }
      const int nts_constant = ceil((t_transition - tmin) / (*constant_max_width_days * DAY));
      if (nts_constant <= 0 || nts_constant >= ntimesteps) {
        fatal_crash(
            "the constant timesteps from tmin {:g} days to TIMESTEP_SIZE_TRANSITION_TIME_DAYS = {:g} need {} of the {} "
            "timesteps, but the count must be above 0 and below the total. Increase num_timesteps in input.toml or "
            "TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS",
            tmin / DAY, *transition_time_days, nts_constant, ntimesteps);
      }
      // NOLINTBEGIN(readability-suspicious-call-argument)
      fill_constant(0, nts_constant, tmin, (t_transition - tmin) / nts_constant);
      fill_logarithmic(nts_constant, ntimesteps - nts_constant, t_transition, tmax);
      // NOLINTEND(readability-suspicious-call-argument)
      break;
    }

    default:
      assert_always(false);
  }

  // and add a dummy timestep which contains the endtime
  // of the calculation
  timesteps[ntimesteps].start = tmax;
  timesteps[ntimesteps].mid = tmax;
  timesteps[ntimesteps].width = 0.;

  // check consistency of start + width = start_next
  for (int n = 1; n < ntimesteps; n++) {
    const auto tsprev_end = timesteps[n - 1].start + timesteps[n - 1].width;
    assert_always(fabs((tsprev_end / timesteps[n].start) - 1.) < 0.001);
  }
  const auto tsfinal_end = timesteps[ntimesteps - 1].start + timesteps[ntimesteps - 1].width;
  assert_always(fabs((tsfinal_end / tmax) - 1.) < 0.001);

  return timesteps;
}

// initialise the timesteps
void setup_timesteps() {
  // t=globals::tmin is the start of the calculation. t=globals::tmax is the end of the calculation.
  // globals::ntimesteps is the number of timesteps

  globals::timesteps = calculate_timesteps(TIMESTEP_SIZE_METHOD, globals::tmin, globals::tmax, globals::ntimesteps,
                                           TIMESTEP_SIZE_CONSTANT_MAX_WIDTH_DAYS, TIMESTEP_SIZE_TRANSITION_TIME_DAYS);

  if constexpr (NLTE_TIME_DEPENDENT_FIRST_TIMESTEP.has_value()) {
    // the backward Euler error of the time-dependent equations is first order in width/mid
    for (int nts = *NLTE_TIME_DEPENDENT_FIRST_TIMESTEP; nts < globals::ntimesteps; nts++) {
      const double width_over_mid = globals::timesteps[nts].width / globals::timesteps[nts].mid;
      if (width_over_mid > 0.1) {
        printlnlog(
            "[warning] timestep {} has a width of {:.2f} times its midpoint time. The time-dependent ionisation and "
            "thermal balance need a ratio of 0.1 or less for an accurate solution",
            nts, width_over_mid);
        break;
      }
    }
  }

  const auto* const method_name = [] {
    switch (TIMESTEP_SIZE_METHOD) {
      case TimeStepSizeMethod::LOGARITHMIC:
        return "logarithmic";
      case TimeStepSizeMethod::CONSTANT:
        return "constant";
      case TimeStepSizeMethod::LOGARITHMIC_THEN_CONSTANT:
        return "logarithmic then constant";
      case TimeStepSizeMethod::CONSTANT_THEN_LOGARITHMIC:
        return "constant then logarithmic";
    }
    return "unknown";
  }();
  printlnlog(
      "timesteps: {} steps from tmin {:.4f} [d] to tmax {:.4f} [d] with {} sizing (first width {:.4f} [d], last "
      "width {:.4f} [d])",
      globals::ntimesteps, globals::tmin / DAY, globals::tmax / DAY, method_name, globals::timesteps[0].width / DAY,
      globals::timesteps[globals::ntimesteps - 1].width / DAY);
}
