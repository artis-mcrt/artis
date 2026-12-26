// Radioactive decays: nuclide properties, decay paths, time-dependent nuclide abundances
// (Bateman equation solutions), and the energy release rates and decay-time sampling used to
// set up the radioactive energy pellets.
//
// Shingles et al. (2023), ApJL, 954, L41, doi:10.3847/2041-8213/acf29a, describe the alpha, beta, and fission
// decay treatment for kilonovae.

#include "decay.h"

#include <algorithm>
#include <array>
#include <cctype>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <format>
#include <functional>
#include <iostream>
#include <iterator>
#include <numbers>
#include <optional>
#include <print>
#include <ranges>
#include <set>
#include <span>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <utility>
#include <vector>

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "gammapkt.h"
#include "globals.h"
#include "grid.h"
#include "input.h"
#include "inputfilestream.h"
#include "mpi_logging.h"
#include "outputfilestream.h"
#include "packet.h"
#include "random.h"
#include "sn3d.h"
#include "toms748.h"

namespace decay {

namespace {

constexpr std::array elsymbols{
    "n",  "H",  "He", "Li", "Be", "B",  "C",  "N",  "O",  "F",  "Ne", "Na",  "Mg", "Al",  "Si", "P",   "S",
    "Cl", "Ar", "K",  "Ca", "Sc", "Ti", "V",  "Cr", "Mn", "Fe", "Co", "Ni",  "Cu", "Zn",  "Ga", "Ge",  "As",
    "Se", "Br", "Kr", "Rb", "Sr", "Y",  "Zr", "Nb", "Mo", "Tc", "Ru", "Rh",  "Pd", "Ag",  "Cd", "In",  "Sn",
    "Sb", "Te", "I",  "Xe", "Cs", "Ba", "La", "Ce", "Pr", "Nd", "Pm", "Sm",  "Eu", "Gd",  "Tb", "Dy",  "Ho",
    "Er", "Tm", "Yb", "Lu", "Hf", "Ta", "W",  "Re", "Os", "Ir", "Pt", "Au",  "Hg", "Tl",  "Pb", "Bi",  "Po",
    "At", "Rn", "Fr", "Ra", "Ac", "Th", "Pa", "U",  "Np", "Pu", "Am", "Cm",  "Bk", "Cf",  "Es", "Fm",  "Md",
    "No", "Lr", "Rf", "Db", "Sg", "Bh", "Hs", "Mt", "Ds", "Rg", "Cn", "Uut", "Fl", "Uup", "Lv", "Uus", "Uuo",
};
constexpr int Z_MAX = elsymbols.size() - 1;

struct DecayDaughter {
  int z{-1};
  int a{-1};
  double yield{0.};
};

struct Nuclide {
  int z{-1};  // atomic number
  int a{-1};  // mass number
  double meanlife{-1};  // mean lifetime before decay [s]
  double endecay_electron{0.};  // average energy per beta- decay in kinetic energy of emitted electrons [erg]
  double endecay_positron{0.};  // average energy per beta+ decay in kinetic energy of emitted positrons [erg]
  double endecay_gamma{0.};  // average energy per decay in gamma rays [erg]
  double endecay_alpha{0.};  // average energy per alpha decay in kinetic energy of alpha particles [erg]
  double endecay_fission{0.};  // average energy per fission decay in kinetic energy of fission fragments [erg]
  // the energy release of each decay type, with the neutrinos [erg]. For a beta-plus decay, the value is Q_EC: the
  // Q value plus the annihilation energy 2 m_e c^2 of the positron. For each other decay type, the value is the Q
  // value (reactant minus product energy).
  std::array<double, DecayType::DECAYTYPE_COUNT> endecay_q = {
      0., 0., 0., 0., 0., 0.,
  };
  std::array<double, DecayType::DECAYTYPE_COUNT> branchprobs = {
      0., 0., 0., 0., 0., 0.,
  };  // branch probability of each decay type

  // (Z, A, yield) of the fission daughters. The yield is the expected number of these daughter nuclei per
  // fission, so the sum over the daughters is the number of fragments per fission.
  std::vector<DecayDaughter> fission_daughters{};  // NOLINT(readability-redundant-member-init)

  // expected number of daughter nuclei produced per decay, i.e. the sum of the daughter yields.
  // One for the single-daughter decays, and two for the binary fission of the tabulated nuclides
  double decay_daughters_yield_sum{1.};
};

// a decay path follows the contribution of an initial nuclide abundance to the last nuclide of the path via
// decays. The last nuclide is the daughter of the last decay.
// every different path within the network is considered, e.g. 56Ni -> 56Co -> 56Fe is separate to 56Ni -> 56Co
struct DecayPath {
  std::vector<int> z;  // atomic number
  std::vector<int> a;  // mass number
  std::vector<int> nucindex;  // index into nuclides list
  std::vector<DecayType> decaytypes;
  std::vector<double> lambdas;
  double branchproduct{
      0.,
  };  // product of all branching factors along the path, accumulated as the path is built
};

std::vector<Nuclide> nuclides;
std::vector<DecayPath> decaypaths;
std::vector<int> decaypath_topnucindex;  // the chain-top nuclide index of each decaypath (flat copy for fast access)
std::vector<int> decaypath_endnucindex;  // the chain-end nuclide index of each decaypath (flat copy for fast access)
// the fraction of the chain-top nuclei of each decaypath that decayed past the end of the chain, at the first
// and at the last time at which a packet can decay. calc_energy_per_massoftopnuc_decaypath() fills both. With
// USE_COMOVING_DENSITY_AND_PROPER_TIME, the fractions are different in each cell, so both vectors stay empty.
std::vector<double> decaypath_fdecayed_tmin;
std::vector<double> decaypath_fdecayed_tmax;
int he4_nucindex = -1;  // the nuclide index of He4 (or -1 if not in the network), the alpha-decay byproduct

struct ZIsotope {
  int a;  // mass number
  int nucindex;
};
// for each atomic number, the (mass number, nuclide index) pairs of that element's nuclides sorted by mass number
std::vector<std::vector<ZIsotope>> isotopes_of_z;
std::vector<bool> alldecaytypes_is_used;

[[nodiscard]] constexpr auto decay_daughters_z_a_prob(const int z_parent, const int a_parent, const DecayType decaytype)
    -> std::vector<DecayDaughter> {
  assert_always(decaytype >= 0);
  assert_always(decaytype < DecayType::DECAYTYPE_COUNT);

  switch (static_cast<enum DecayType>(decaytype)) {
    case DecayType::DECAYTYPE_ALPHA: {
      return {
          DecayDaughter{
              .z = z_parent - 2,
              .a = a_parent - 4,
              .yield = 1.,
          },
      };  // lose two protons and two neutrons (He4 handled separately)
    }
    case DecayType::DECAYTYPE_BETAPLUS:
    case DecayType::DECAYTYPE_ELECTRONCAPTURE: {
      return {DecayDaughter{.z = z_parent - 1, .a = a_parent, .yield = 1.}};  // lose a proton, gain a neutron
    }
    case DecayType::DECAYTYPE_BETAMINUS: {
      return {DecayDaughter{.z = z_parent + 1, .a = a_parent, .yield = 1.}};  // lose a neutron, gain a proton
    }
    case DecayType::DECAYTYPE_SPONTFISSION: {
      const auto nucindex = get_nucindex(z_parent, a_parent);
      assert_always(!nuclides[nucindex].fission_daughters.empty());
      return nuclides[nucindex].fission_daughters;
    }
    case DecayType::DECAYTYPE_NONE: {
      return {DecayDaughter{.z = -1, .a = -1, .yield = 0.}};  // no daughter
    }
    case DecayType::DECAYTYPE_COUNT: {
      assert_always(false);
    }
  }
  return {DecayDaughter{.z = -1, .a = -1, .yield = 0.}};  // no daughter
}

// Get the probability that a decay of decaytype occurs
[[nodiscard]] auto get_nuc_decaybranchprob(const int nucindex, const DecayType decaytype) -> double {
  assert_testmodeonly(nucindex >= 0);
  assert_testmodeonly(nucindex < std::ssize(nuclides));
  assert_testmodeonly(decaytype >= 0);
  assert_testmodeonly(decaytype < DecayType::DECAYTYPE_COUNT);
  return nuclides[nucindex].branchprobs[decaytype];
}

[[nodiscard]] auto nucmass(int nucindex) -> double { return get_nuc_a(nucindex) * AMU; }

// get the nuclide array index from the atomic number and mass number
[[nodiscard]] auto get_nucindex_or_neg_one(const int z, const int a) -> int {
  assert_testmodeonly(std::ssize(nuclides) > 0);
  const auto it = std::ranges::find_if(nuclides, [z, a](const auto& nuc) { return nuc.z == z && nuc.a == a; });
  return it != nuclides.end() ? static_cast<int>(std::ranges::distance(nuclides.begin(), it)) : -1;
}

[[nodiscard]] auto get_meanlife(const int nucindex) -> double {
  assert_testmodeonly(nucindex >= 0);
  assert_testmodeonly(nucindex < std::ssize(nuclides));
  return nuclides[nucindex].meanlife;
}

void printout_nuclidename(const int z, const int a) { printlog("(Z={}){}{}", z, get_elname(z), a); }

void printout_nuclidemeanlife(const int z, const int a) {
  const int nucindex = get_nucindex(z, a);
  if (get_meanlife(nucindex) > 0.) {
    printlog("[tau {:.1e}s]", get_meanlife(nucindex));
  } else {
    printlog("[stable]");
  }
}

// decay energy in the form of kinetic energy of electrons, positrons, or alpha particles,
// depending on the relevant decay type (but not including neutrinos)
[[nodiscard]] auto nucdecayenergyparticle(const int nucindex, const DecayType decaytype) -> double {
  assert_testmodeonly(decaytype >= 0);
  assert_testmodeonly(decaytype < DecayType::DECAYTYPE_COUNT);

  switch (decaytype) {
    case DecayType::DECAYTYPE_ALPHA: {
      return nuclides[nucindex].endecay_alpha;
    }
    case DecayType::DECAYTYPE_BETAPLUS: {
      return nuclides[nucindex].endecay_positron;
    }
    case DecayType::DECAYTYPE_ELECTRONCAPTURE: {
      return 0.;
    }
    case DecayType::DECAYTYPE_BETAMINUS: {
      return nuclides[nucindex].endecay_electron;
    }
    case DecayType::DECAYTYPE_SPONTFISSION: {
      return nuclides[nucindex].endecay_fission;
    }
    case DecayType::DECAYTYPE_NONE: {
      return 0.;
    }
    default: {
      fatal_crash("Unknown decay type {}", static_cast<int>(decaytype));
    }
  }
}

// energy release per decay [erg] of the given decay type, e.g. DecayType::DECAYTYPE_BETAPLUS (excludes neutrinos)
[[nodiscard]] auto nucdecayenergy(const int nucindex, const DecayType decaytype) -> double {
  const double endecay = nuclides[nucindex].endecay_gamma + nucdecayenergyparticle(nucindex, decaytype);

  return endecay;
}

[[nodiscard]] auto nucdecayenergyqval(const int nucindex, const DecayType decaytype) -> double {
  return nuclides[nucindex].endecay_q[decaytype];
}

// the energy of a decaypath is the decay energy of the last decaying nuclide, the second-last nuclide of the chain
[[nodiscard]] auto get_decaypath_lastdecayenergy(const DecayPath& decaypath) -> double {
  const auto secondlastindex = decaypath.nucindex.size() - 2;
  assert_testmodeonly(decaypath.decaytypes[secondlastindex] != DecayType::DECAYTYPE_NONE);
  assert_testmodeonly(decaypath.lambdas[secondlastindex] > 0.);
  assert_testmodeonly(decaypath.decaytypes.back() == DecayType::DECAYTYPE_NONE);
  // Normalize decay energy by decay_daughters_yield_sum to properly distribute energy among probabilistic fission
  // product outcomes. This avoids multiply counting the decay energy, since each daughter product will have it's own
  // separate decaypath that differs only in the last nuclide.
  const auto nucindex = decaypath.nucindex[secondlastindex];
  return nucdecayenergy(nucindex, decaypath.decaytypes[secondlastindex]) / nuclides[nucindex].decay_daughters_yield_sum;
}

[[nodiscard]] auto get_str_decaytype(const DecayType decaytype) -> std::string_view {
  switch (decaytype) {
    case DecayType::DECAYTYPE_ALPHA: {
      return "alpha";
    }
    case DecayType::DECAYTYPE_BETAPLUS: {
      return "beta+";
    }
    case DecayType::DECAYTYPE_ELECTRONCAPTURE: {
      return "ec";
    }
    case DecayType::DECAYTYPE_BETAMINUS: {
      return "beta-";
    }
    case DecayType::DECAYTYPE_SPONTFISSION: {
      return "sf";
    }
    case DecayType::DECAYTYPE_NONE: {
      return "none";
    }
    default:
      return "unknown";
  }
}

void printout_decaypath(const int decaypathindex) {
  assert_always(!decaypaths.empty());
  const auto& decaypath = decaypaths[decaypathindex];
  printlog(" decaypath {}: ", decaypathindex);

  for (const auto [decaytype, z, a] : std::views::zip(decaypath.decaytypes, decaypath.z, decaypath.a)) {
    printout_nuclidename(z, a);
    printout_nuclidemeanlife(z, a);

    if (decaytype != DecayType::DECAYTYPE_NONE) {
      printlog(" -> {} -> ", get_str_decaytype(decaytype));
    }
  }

  printlnlog("");
}

// The Bateman solution in calculate_decaychain() is singular when two nuclides in a chain have exactly
// equal decay constants. Rather than failing an assertion deep inside packet setup, detect this
// input-data problem up front and report the offending chain.
void abort_if_decaypath_has_duplicate_lambdas() {
  for (int decaypathindex = 0; decaypathindex < get_num_decaypaths(); decaypathindex++) {
    const auto& lambdas = decaypaths[decaypathindex].lambdas;
    for (auto i = 0Z; i < std::ssize(lambdas); i++) {
      for (auto j = i + 1; j < std::ssize(lambdas); j++) {
        if (lambdas[i] > 0. && lambdas[i] == lambdas[j]) {
          printout_decaypath(decaypathindex);
          fatal_crash(
              "decay path contains two nuclides with identical decay constants {:g} [1/s], which makes the "
              "Bateman solution singular. Slightly perturb one of the mean lifetimes in the decay data to break the "
              "degeneracy.",
              lambdas[i]);
        }
      }
    }
  }
}

// follow decays at the ends of the current list of decaypaths to get decaypaths from all descendants
void extend_lastdecaypath(std::vector<DecayPath>& localdecaypaths) {
  const auto initial_last_decaypath = localdecaypaths.back();

  const int end_nucindex = initial_last_decaypath.nucindex.back();
  if ((get_meanlife(end_nucindex) <= 0.)) {
    // daughter is stable: no extension possible
    return;
  }
  const int prev_end_z = initial_last_decaypath.z.back();
  const int prev_end_a = initial_last_decaypath.a.back();
  for (const auto decaytypeindex : all_decaytypes) {
    if (get_nuc_decaybranchprob(end_nucindex, decaytypeindex) == 0.) {
      continue;
    }

    for (const auto& daughter : decay_daughters_z_a_prob(prev_end_z, prev_end_a, decaytypeindex)) {
      // check for nuclide in existing path, which would indicate a loop
      for (const auto [z, a] : std::views::zip(initial_last_decaypath.z, initial_last_decaypath.a)) {
        if (z == daughter.z && a == daughter.a) {
          std::string chain;
          for (const auto [chain_z, chain_a] : std::views::zip(initial_last_decaypath.z, initial_last_decaypath.a)) {
            chain += std::format("(Z={},A={}) -> ", chain_z, chain_a);
          }
          fatal_crash("loop in nuclear decay chain: {}(Z={},A={}) already occurred", chain, daughter.z, daughter.a);
        }
      }
      const auto daughter_nucindex = get_nucindex(daughter.z, daughter.a);
      auto newdecaypath = initial_last_decaypath;
      newdecaypath.z.push_back(daughter.z);
      newdecaypath.a.push_back(daughter.a);
      newdecaypath.nucindex.push_back(daughter_nucindex);
      newdecaypath.decaytypes.back() = decaytypeindex;  // replace the DECAYTYPE_NONE at end with this decay type
      newdecaypath.decaytypes.push_back(DecayType::DECAYTYPE_NONE);  // add new DECAYTYPE_NONE at end
      newdecaypath.branchproduct *= get_nuc_decaybranchprob(end_nucindex, decaytypeindex) * daughter.yield;
      localdecaypaths.push_back(newdecaypath);

      extend_lastdecaypath(localdecaypaths);
    }
  }
}

auto find_decaypaths(const std::span<const int> custom_zlist, const std::span<const int> custom_alist,
                     const std::vector<Nuclide>& standard_nuclides) -> std::vector<DecayPath> {
  std::vector<DecayPath> localdecaypaths;
  for (int startnucindex = 0; startnucindex < std::ssize(nuclides); startnucindex++) {
    if (get_meanlife(startnucindex) <= 0.) {
      continue;  // skip stable nuclides as start points
    }
    const int z = get_nuc_z(startnucindex);
    const int a = get_nuc_a(startnucindex);

    for (const auto decaytype : all_decaytypes) {
      if (get_nuc_decaybranchprob(startnucindex, decaytype) == 0.) {
        continue;
      }
      bool is_custom_nuclide = false;
      for (auto i = 0Z; i < std::ssize(custom_zlist); i++) {
        if ((z == custom_zlist[i]) && (a == custom_alist[i])) {
          is_custom_nuclide = true;
          break;
        }
      }
      // skip path if it doesn't start from a nuclide in the custom or standard input lists
      // i.e. the first nuclide will have zero initial abundance anyway
      if (!is_custom_nuclide && !std::ranges::any_of(standard_nuclides, [z, a](const auto& stdnuc) {
            return (z == stdnuc.z) && (a == stdnuc.a);
          })) {
        continue;
      }

      for (const auto& daughter : decay_daughters_z_a_prob(z, a, decaytype)) {
        localdecaypaths.push_back({
            .z = {z, daughter.z},
            .a = {a, daughter.a},
            .nucindex = {startnucindex, get_nucindex(daughter.z, daughter.a)},
            .decaytypes = {decaytype, DecayType::DECAYTYPE_NONE},
            .lambdas = {},
            .branchproduct = get_nuc_decaybranchprob(startnucindex, decaytype) * daughter.yield,
        });

        extend_lastdecaypath(localdecaypaths);  // take this single step chain and find all descendants
      }
    }
  }

  std::ranges::SORT_OR_STABLE_SORT(localdecaypaths, [](const DecayPath& d1, const DecayPath& d2) {
    // true if d1 < d2
    // chains are sorted by mass number, then atomic number, then length
    const auto d1_length = std::ssize(d1.z);
    const auto d2_length = std::ssize(d2.z);
    // the sort key excludes the last nuclide of each path, which is the daughter of the last decay
    // TODO: it would probably be better to sort by all items in reverse order
    const auto smallestpathlength = std::min(d1_length, d2_length) - 1;
    for (auto i = 0Z; i < smallestpathlength; i++) {
      if (d1.a[i] != d2.a[i]) {
        return d1.a[i] < d2.a[i];
      }
      if (d1.z[i] != d2.z[i]) {
        return d1.z[i] < d2.z[i];
      }
    }

    // one is an extension of the other, so place the shorter one first
    return d1_length < d2_length;
  });

  for (auto& decaypath : localdecaypaths) {
    // all nuclei in the path (except for the last one, which is allowed to be stable) must have a mean life >0
    assert_always(std::all_of(decaypath.nucindex.cbegin(), decaypath.nucindex.cend() - 1,
                              [](const auto nucindex) { return get_meanlife(nucindex) > 0.; }));

    assert_always(decaypath.decaytypes.back() == DecayType::DECAYTYPE_NONE);

    // convert mean lifetimes to decay constants
    decaypath.lambdas.resize(decaypath.nucindex.size(), -1.);
    std::ranges::transform(decaypath.nucindex, decaypath.lambdas.begin(), [](const auto nucindex) {
      const double meanlife = get_meanlife(nucindex);
      // last nuclide might be stable (meanlife <= 0.)
      const double lambda = (meanlife > 0.) ? 1. / meanlife : 0.;
      return lambda;
    });
  }
  localdecaypaths.shrink_to_fit();

  return localdecaypaths;
}

// true if any decay path takes an alpha decay step. The alpha decay steps produce He4 outside of the
// decay paths (see decay_daughters_z_a_prob), so the network then needs the He4 nuclide.
[[nodiscard]] auto decaypaths_produce_he4() -> bool {
  return std::ranges::any_of(decaypaths, [](const auto& decaypath) {
    return std::ranges::contains(decaypath.decaytypes, DecayType::DECAYTYPE_ALPHA);
  });
}

// remove nuclides that are not a standard or custom input-specified nuclide, or connected to these by decays
void filter_unused_nuclides(const std::span<const int> custom_zlist, const std::span<const int> custom_alist,
                            const std::vector<Nuclide>& standard_nuclides) {
  const bool keep_he4 = decaypaths_produce_he4();
  std::erase_if(nuclides, [&](const auto& nuc) {
    // keep He4 if the decay paths produce it, because it is in no decay path itself
    if (keep_he4 && nuc.z == 2 && nuc.a == 4) {
      return false;
    }
    // keep nucleus if it is in the standard list
    if (std::ranges::any_of(standard_nuclides,
                            [&](const auto& stdnuc) { return (stdnuc.z == nuc.z) && (stdnuc.a == nuc.a); })) {
      return false;
    }
    // keep nucleus if it is in the custom list
    for (const auto [z, a] : std::views::zip(custom_zlist, custom_alist)) {
      if ((z == nuc.z) && (a == nuc.a)) {
        return false;
      }
    }

    const bool in_any_decaypath = std::ranges::any_of(decaypaths, [&nuc](const auto& decaypath) {
      return std::ranges::any_of(std::views::zip(decaypath.z, decaypath.a), [&nuc](const auto& z_and_a) {
        const auto [z, a] = z_and_a;
        return z == nuc.z && a == nuc.a;
      });
    });

    return !in_any_decaypath;
  });
  nuclides.shrink_to_fit();

  // update the nuclide indices in the decay paths after we possibly removed some nuclides
  for (auto& decaypath : decaypaths) {
    std::ranges::transform(decaypath.z, decaypath.a, decaypath.nucindex.begin(),
                           [](const auto z, const auto a) { return get_nucindex(z, a); });
  }
}

// the chain-end abundance per unit chain-top initial abundance for one decaypath at the given time, with the
// chain end treated as stable (so it counts the fraction of chain-top nuclei that decayed past the chain end).
// With useexpansionfactor each decay at t_decay counts as t_decay / time, the adiabatic loss of its photon energy
// from the decay to the given time (equation 18 of Lucy 2005, A&A, 429, 19-30, doi:10.1051/0004-6361:20041656).
// The time is in the rest frame, and grid::get_lorentz_factor() converts its intervals to the proper time.
auto calc_decaypath_unitfactor(const int decaypathindex, const double time, const double lorentz_factor,
                               const bool useexpansionfactor) -> double {
  auto lambdas = decaypaths[decaypathindex].lambdas;
  lambdas[lambdas.size() - 1] = 0.;
  const double t_model = grid::get_t_model();
  const double proper_time_since_t_model = (time - t_model) / lorentz_factor;
  if (!useexpansionfactor) {
    return calculate_decaychain(1., lambdas, proper_time_since_t_model, false);
  }
  // calculate_decaychain() weights a decay with (t_decay - t_model) / (time - t_model). The sum with the decayed
  // fraction gives (t_model + (t_decay - t_model)) / time = t_decay / time.
  assert_always(time > t_model);
  return ((t_model * calculate_decaychain(1., lambdas, proper_time_since_t_model, false)) +
          ((time - t_model) * calculate_decaychain(1., lambdas, proper_time_since_t_model, true))) /
         time;
}

// the first time at which a packet can decay. Initial packets can decay from the model snapshot time.
[[nodiscard]] auto get_tdecaymin() -> double { return INITIAL_PACKETS_ON ? grid::get_t_model() : globals::tmin; }

// Decay energy [erg] per gram of the chain-top nuclide that one decay path releases in a time interval. The parameters
// are the fractions of the chain-top nuclei that decayed past the end of the chain at the two ends of the interval.
[[nodiscard]] auto get_decaypath_energy_per_massoftopnuc(const int decaypathindex, const double fdecayed_tmin,
                                                         const double fdecayed_tmax) -> double {
  const auto& decaypath = decaypaths[decaypathindex];
  const double fdecayed = std::max(0., fdecayed_tmax - fdecayed_tmin);
  const double energy_per_massoftopnuc =
      decaypath.branchproduct * fdecayed * get_decaypath_lastdecayenergy(decaypath) / nucmass(decaypath.nucindex[0]);
  assert_always(std::isfinite(energy_per_massoftopnuc));
  return energy_per_massoftopnuc;
}

// a decay path that sample_decaypath() selected for a pellet, with its values in the cell of the pellet
struct SampledDecayPath {
  int decaypathindex{-1};
  // the fractions of the chain-top nuclei that decayed past the end of the chain at get_tdecaymin() and at
  // globals::tmax
  double fdecayed_tmin{0.};
  double fdecayed_tmax{0.};
  double energy_per_massoftopnuc{0.};  // the energy of get_decaypath_energy_per_massoftopnuc() [erg/g]
};

// Sample a decay path of the cell in proportion to the decay energy that it releases in the simulation time. The result
// has no value if the sample is the initial thermal energy of the cell (INITIAL_PACKETS_ON).
[[nodiscard]] auto sample_decaypath(const int nonemptymgi,
                                    const std::span<const double> energy_per_massoftopnuc_decaypath_max_over_cells,
                                    rngstate_type& rngstate) -> std::optional<SampledDecayPath> {
  assert_testmodeonly(std::ssize(energy_per_massoftopnuc_decaypath_max_over_cells) == get_num_decaypaths());
  const int num_decaypaths = static_cast<int>(std::ssize(energy_per_massoftopnuc_decaypath_max_over_cells));
  const auto mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);

  // decay channels include all radioactive decay paths, and possibly also an initial cell energy channel
  const int num_decaychannels = num_decaypaths + (INITIAL_PACKETS_ON ? 1 : 0);

  auto cumulative_en_sum = std::vector<double>(num_decaychannels, 0.);
  double energysum = 0.;

  // add the radioactive decay paths
  for (int decaypathindex = 0; decaypathindex < num_decaypaths; decaypathindex++) {
    energysum += grid::get_modelinitnucmassfrac(mgi, decaypath_topnucindex[decaypathindex]) *
                 energy_per_massoftopnuc_decaypath_max_over_cells[decaypathindex];
    cumulative_en_sum[decaypathindex] = energysum;
  }

  if (num_decaychannels > num_decaypaths) {
    // the t_model / tmin expansion factor was already applied at model read in
    // so "init" here means at tmin
    energysum += grid::get_initenergyq(mgi);
    cumulative_en_sum[num_decaychannels - 1] = energysum;
  }

  assert_testmodeonly(cumulative_en_sum[num_decaychannels - 1] > 0.);

  while (true) {
    const double zrand_en = rng_uniform(rngstate) * cumulative_en_sum[num_decaychannels - 1];

    // first decaychannelindex such that cumulative_en_sum[decaychannelindex] > zrand_en
    const int decaychannelindex = int_index_upperbound(cumulative_en_sum, zrand_en);

    assert_always(decaychannelindex >= 0);
    assert_always(decaychannelindex < num_decaychannels);

    if (decaychannelindex >= num_decaypaths) {
      return std::nullopt;
    }

    const double energy_per_massoftopnuc_max_over_cells =
        energy_per_massoftopnuc_decaypath_max_over_cells[decaychannelindex];
    if constexpr (USE_COMOVING_DENSITY_AND_PROPER_TIME) {
      // A rejection with the energy of this cell gives the correct distribution, and it needs no Bateman sum for the
      // other decay paths.
      const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);
      const double fdecayed_tmin = calc_decaypath_unitfactor(decaychannelindex, get_tdecaymin(), lorentz_factor, false);
      const double fdecayed_tmax = calc_decaypath_unitfactor(decaychannelindex, globals::tmax, lorentz_factor, false);
      const double energy_per_massoftopnuc =
          get_decaypath_energy_per_massoftopnuc(decaychannelindex, fdecayed_tmin, fdecayed_tmax);
      if ((rng_uniform(rngstate) * energy_per_massoftopnuc_max_over_cells) < energy_per_massoftopnuc) {
        return SampledDecayPath{
            .decaypathindex = decaychannelindex,
            .fdecayed_tmin = fdecayed_tmin,
            .fdecayed_tmax = fdecayed_tmax,
            .energy_per_massoftopnuc = energy_per_massoftopnuc,
        };
      }
    } else {
      // the energy and the decayed fractions are the same in all cells, so the fractions come from the cache
      assert_always(!decaypath_fdecayed_tmin.empty());
      return SampledDecayPath{
          .decaypathindex = decaychannelindex,
          .fdecayed_tmin = decaypath_fdecayed_tmin[decaychannelindex],
          .fdecayed_tmax = decaypath_fdecayed_tmax[decaychannelindex],
          .energy_per_massoftopnuc = energy_per_massoftopnuc_max_over_cells,
      };
    }
  }
}

// Sample the decay time of a pellet in the rest frame. The decayed fractions of sampled_decaypath are for tdecaymin and
// tdecaymax.
auto sample_decaytime(const SampledDecayPath& sampled_decaypath, const double tdecaymin, const double tdecaymax,
                      const double lorentz_factor, rngstate_type& rngstate) -> double {
  const int decaypathindex = sampled_decaypath.decaypathindex;
  const double fdecayed_tmin = sampled_decaypath.fdecayed_tmin;
  const double fdecayed_tmax = sampled_decaypath.fdecayed_tmax;
  // the fraction that decays inside the time range. get_decaypath_energy_per_massoftopnuc() uses the same
  // fraction for the decay energy that this decaypath releases.
  const double fdecayed_inrange = fdecayed_tmax - fdecayed_tmin;

  // The rejection method below accepts this fraction of its draws, so it needs 1 / fdecayed_inrange draws on
  // average. A chain with a mean lifetime much longer than the time range therefore needs too many draws.
  // The float random generator also has a shortest possible lifetime of 6e-8 mean lifetimes, which is 140000
  // days for U238. The rejection method then accepts no draw at all and does not stop.
  constexpr double max_mean_rejection_draws = 1e6;
  if ((fdecayed_inrange * max_mean_rejection_draws) < 1.) {
    // Invert the cumulative probability of the chain lifetime. This gives the same distribution as the
    // rejection method, but it costs a root find, so the rejection method stays for the usual case.
    const double fdecayed_sampled = std::lerp(fdecayed_tmin, fdecayed_tmax, static_cast<double>(rng_uniform(rngstate)));
    auto num_iterations = static_cast<std::uintmax_t>(50);
    const auto [tdecay_lower, tdecay_upper] = toms748_solve(
        [decaypathindex, lorentz_factor, fdecayed_sampled](const double time) {
          return calc_decaypath_unitfactor(decaypathindex, time, lorentz_factor, false) - fdecayed_sampled;
        },
        tdecaymin, tdecaymax, fdecayed_tmin - fdecayed_sampled, fdecayed_tmax - fdecayed_sampled, ftol<1e-12>,
        num_iterations);
    return std::clamp(0.5 * (tdecay_lower + tdecay_upper), std::nextafter(tdecaymin, tdecaymax),
                      std::nextafter(tdecaymax, tdecaymin));
  }

  double tdecay = -1;
  const double t_model = grid::get_t_model();
  // rejection method. draw random times with the right distribution until they are within the correct range.
  while (tdecay <= tdecaymin || tdecay >= tdecaymax) {
    tdecay = t_model;  // can't decay before initial model snapshot time
    const auto maxlength = std::ssize(decaypaths[decaypathindex].nucindex) - 1;
    for (auto i = 0Z; i < maxlength; i++) {
      tdecay -= get_meanlife(decaypaths[decaypathindex].nucindex[i]) * lorentz_factor *
                std::log(static_cast<double>(rng_uniform_pos(rngstate)));
    }
  }
  return tdecay;
}

// Get the total decay power per mass [erg/s/g] for a given decay path, as the comoving energy per proper time.
// We only count the power from the last decay in the chain to avoid double counting of decay energy (all sub paths are
// handled separately)
[[nodiscard]] auto get_decaypath_power_per_ejectamass(const int decaypathindex, const int nonemptymgi,
                                                      const double time) -> double {
  // only the decays of the last decaying nuclide, fed by the initial abundance of the chain-top nuclide, are
  // counted. For a path with one decay, both are the same nuclide.

  const auto& decaypath = decaypaths[decaypathindex];
  const int nucindex_top = decaypath.nucindex[0];
  const int modelgridindex = grid::get_mgi_of_nonemptymgi(nonemptymgi);

  const double top_initabund = grid::get_modelinitnucmassfrac(modelgridindex, nucindex_top) / nucmass(nucindex_top);
  if (top_initabund <= 0.) {
    return 0.;
  }

  const double proper_time_since_t_model = (time - grid::get_t_model()) / grid::get_lorentz_factor(nonemptymgi);

  const auto lambdas = std::span{decaypath.lambdas}.first(decaypath.lambdas.size() - 1);  // exclude the decay daughter

  const double endecay = get_decaypath_lastdecayenergy(decaypath);
  // contribution to the end nuclide abundance from the top of chain (could be a length-one chain
  // Z,A_top = Z,A_end so contribution would be from init abundance only)
  const double decayingnucabund =
      decaypath.branchproduct * calculate_decaychain(top_initabund, lambdas, proper_time_since_t_model, false);

  const int lastdecay_nucindex = decaypath.nucindex[decaypath.nucindex.size() - 2];

  const double decaypower = endecay * decayingnucabund / get_meanlife(lastdecay_nucindex);

  assert_always(decaypower >= 0.);
  assert_always(std::isfinite(decaypower));

  return decaypower;
}

auto write_nuclides_list() {
  auto nuclides_file = open_output_file("nuclides.out");
  std::println(nuclides_file, "#nucindex Z A");
  for (int nucindex = 0; nucindex < std::ssize(nuclides); nucindex++) {
    std::println(nuclides_file, "{} {} {}", nucindex, get_nuc_z(nucindex), get_nuc_a(nucindex));
  }
  nuclides_file.close();
  assert_always(!nuclides_file.fail());  // e.g. a full disk
}

}  // anonymous namespace

[[gnu::pure]] [[nodiscard]] auto get_num_nuclides() -> ptrdiff_t { return std::ssize(nuclides); }

[[gnu::pure]] [[nodiscard]] auto get_num_decaypaths() -> int { return static_cast<int>(decaypaths.size()); }

// Return the atomic number of an element symbol, e.g. 26 for Fe, or -1 if no element has that symbol. The case of
// the letters has no effect.
[[nodiscard]] auto get_atomic_number_of_elsymbol(const std::string_view elsymbol) -> int {
  for (int z = 1; z <= Z_MAX; z++) {
    if (std::ranges::equal(
            elsymbol, std::string_view{elsymbols.at(z)},
            [](const unsigned char a, const unsigned char b) { return std::tolower(a) == std::tolower(b); })) {
      return z;
    }
  }
  return -1;
}

[[nodiscard]] auto get_elname(const int z) -> std::string {
  assert_testmodeonly(z <= Z_MAX);
  return elsymbols.at(z);
}

[[nodiscard]] auto get_nuc_z(const int nucindex) -> int {
  assert_testmodeonly(nucindex >= 0);
  assert_testmodeonly(nucindex < std::ssize(nuclides));
  return nuclides[nucindex].z;
}

[[nodiscard]] auto get_nuc_a(const int nucindex) -> int {
  assert_testmodeonly(nucindex >= 0);
  assert_testmodeonly(nucindex < std::ssize(nuclides));
  return nuclides[nucindex].a;
}

// get the nuclide array index from the atomic number and mass number
[[nodiscard]] auto get_nucindex(const int z, const int a) -> int {
  const int nucindex = get_nucindex_or_neg_one(z, a);
  if (nucindex >= 0) {
    return nucindex;
  }
  fatal_crash("nuclide Z={} A={} not found in nuclide list", z, a);
}

// check if nuclide exists in the simulation
[[nodiscard]] auto nuc_exists(const int z, const int a) -> bool { return get_nucindex_or_neg_one(z, a) >= 0; }

// average energy per decay in the form of gamma rays [erg]
[[nodiscard]] auto nucdecayenergygamma(const int nucindex) -> double { return nuclides[nucindex].endecay_gamma; }

// set average energy per decay in the form of gamma rays [erg]
void set_nucdecayenergygamma(const int nucindex, const double value) { nuclides[nucindex].endecay_gamma = value; }

// convert the name of a nuclide to its atomic number, e.g. Ni56 to 28. The case of the name has no effect.
// The neutron (Z = 0) is not an element, thus only the mass number 1 separates it from nitrogen: n1 and N1 are the
// neutron, and each other mass number gives nitrogen, e.g. n14 and N14.
auto get_nucstring_z(const std::string& strnuc) -> int {
  const auto to_lowercase = [](const std::string_view text) {
    std::string lowercase_text;
    for (const unsigned char c : text) {
      lowercase_text.push_back(static_cast<char>(std::tolower(c)));
    }
    return lowercase_text;
  };

  std::string elsymbol_lowercase = to_lowercase(strnuc);
  std::erase_if(elsymbol_lowercase, [](const unsigned char c) { return std::isdigit(c) != 0; });

  const int a = get_nucstring_a(strnuc);
  if (elsymbol_lowercase == "n" && a == 1) {
    return 0;
  }

  for (int z = 1; z <= Z_MAX; z++) {
    if (elsymbol_lowercase == to_lowercase(elsymbols.at(z))) {
      if (a < z) {
        fatal_crash("the nuclide string '{}' has the mass number {}, which is below its atomic number {}", strnuc, a,
                    z);
      }
      return z;
    }
  }
  fatal_crash("Could not match the nuclide string '{}' to an element", strnuc);
}

// convert something like Ni56 to integer 56
auto get_nucstring_a(const std::string& strnuc) -> int {
  // find first digit character
  auto i = 0ZU;
  for (; i < strnuc.length(); i++) {
    if (std::isdigit(static_cast<unsigned char>(strnuc[i])) != 0) {
      break;
    }
  }

  // remove the non-digit charts
  const std::string strmassnum = strnuc.substr(i);

  const int a = std::atoi(strmassnum.c_str());
  if (a <= 0) {
    fatal_crash("the nuclide string '{}' must end with a positive mass number", strnuc);
  }
  return a;
}

namespace {

// add the standard set of nuclides for the classical double-decay chains (56Ni, 57Ni, 48Cr,
// and 52Fe parents) with hardcoded decay data
void add_standard_nuclides() {
  // Ni57
  nuclides.push_back({.z = 28, .a = 57, .meanlife = 51.36 * HOUR});
  nuclides.back().endecay_positron = 0.354 * MEV;
  nuclides.back().branchprobs[DECAYTYPE_BETAPLUS] = 0.436;
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1. - 0.436;
  const double ni57_q_ec = 3.261697 * MEV;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = ni57_q_ec;
  // the beta-plus decay releases Q_EC in total: the kinetic energy Q_EC - 2 m_e c^2 and the annihilation
  // energy 2 m_e c^2 of the positron
  nuclides.back().endecay_q[DECAYTYPE_BETAPLUS] = ni57_q_ec;

  // Ni56: the half-life 6.075 d gives the mean life 8.7644 d. The half-lives of Ni56 and Co56 are from the
  // evaluation for A = 56 of Huo Junde, Huo Su & Yang Dong (2011), Nucl. Data Sheets, 112, 1513-1645,
  // doi:10.1016/j.nds.2011.04.004.
  nuclides.push_back({.z = 28, .a = 56, .meanlife = 8.7644 * DAY});
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1.;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = 2.132869 * MEV;

  // Co56: the half-life 77.236 d gives the mean life 111.428 d
  nuclides.push_back({.z = 27, .a = 56, .meanlife = 111.428 * DAY});
  nuclides.back().endecay_positron = 0.63 * MEV;
  nuclides.back().branchprobs[DECAYTYPE_BETAPLUS] = 0.19;
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1 - 0.19;
  const double co56_q_ec = 4.566645 * MEV;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = co56_q_ec;
  // the beta-plus decay releases Q_EC in total: the kinetic energy Q_EC - 2 m_e c^2 and the annihilation
  // energy 2 m_e c^2 of the positron
  nuclides.back().endecay_q[DECAYTYPE_BETAPLUS] = co56_q_ec;

  // Cr48
  nuclides.push_back({.z = 24, .a = 48, .meanlife = 1.29602 * DAY});
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1.;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = 1.656692 * MEV;

  // V48
  nuclides.push_back({.z = 23, .a = 48, .meanlife = 23.0442 * DAY});
  nuclides.back().branchprobs[DECAYTYPE_BETAPLUS] = 0.499;
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1. - 0.499;
  nuclides.back().endecay_positron = 0.290 * MEV;
  const double v48_q_ec = 4.014947 * MEV;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = v48_q_ec;
  // the beta-plus decay releases Q_EC in total: the kinetic energy Q_EC - 2 m_e c^2 and the annihilation
  // energy 2 m_e c^2 of the positron
  nuclides.back().endecay_q[DECAYTYPE_BETAPLUS] = v48_q_ec;

  // Co57
  nuclides.push_back({.z = 27, .a = 57, .meanlife = 392.03 * DAY});
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1.;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = 0.836359 * MEV;

  // Fe52 decays to the 21.1 min state of Mn52, and that state decays to Cr52. The decay data of both come from the
  // evaluation for A = 52 of Yang Dong & Huo Junde (2015), Nucl. Data Sheets, 128, 185-314,
  // doi:10.1016/j.nds.2015.08.003. These data are the beta-plus shares, the mean positron energies, and the lines of
  // data/gamma_fe52.txt and data/gamma_mn52.txt.
  nuclides.push_back({.z = 26, .a = 52, .meanlife = 0.497429 * DAY});
  nuclides.back().endecay_positron = 0.340 * MEV;
  nuclides.back().branchprobs[DECAYTYPE_BETAPLUS] = 0.5549;
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1. - 0.5549;
  const double fe52_q_ec = 2.001543 * MEV;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = fe52_q_ec;
  // the beta-plus decay releases Q_EC in total: the kinetic energy Q_EC - 2 m_e c^2 and the annihilation
  // energy 2 m_e c^2 of the positron
  nuclides.back().endecay_q[DECAYTYPE_BETAPLUS] = fe52_q_ec;

  // Mn52: the 21.1 min state. Its isomeric transition (1.78%) counts as an electron capture, and the gamma-ray table
  // holds its 377.7 keV line.
  nuclides.push_back({.z = 25, .a = 52, .meanlife = 0.0211395 * DAY});
  nuclides.back().endecay_positron = 1.1723 * MEV;
  nuclides.back().branchprobs[DECAYTYPE_BETAPLUS] = 0.9661;
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1. - 0.9661;
  const double mn52_q_ec = 5.085870 * MEV;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = mn52_q_ec;
  // the beta-plus decay releases Q_EC in total: the kinetic energy Q_EC - 2 m_e c^2 and the annihilation
  // energy 2 m_e c^2 of the positron
  nuclides.back().endecay_q[DECAYTYPE_BETAPLUS] = mn52_q_ec;
}

// add the electron capture and beta-plus emitters that no decay data file has. They are not standard nuclides, which
// are the nuclides of the fixed columns of the old model.txt format.
void add_electroncapture_betaplus_nuclides() {
  // Sc44: the half-life 4.0420 h. The values are from the evaluation of Chen & Singh (2023), Nucl. Data Sheets, 190,
  // 1-318, doi:10.1016/j.nds.2023.06.001.
  nuclides.push_back({.z = 21, .a = 44, .meanlife = 4.0420 * HOUR / std::numbers::ln2});
  nuclides.back().endecay_positron = 0.6302 * MEV;
  nuclides.back().branchprobs[DECAYTYPE_BETAPLUS] = 0.94278;
  nuclides.back().branchprobs[DECAYTYPE_ELECTRONCAPTURE] = 1. - 0.94278;
  const double sc44_q_ec = 3.652695 * MEV;
  nuclides.back().endecay_q[DECAYTYPE_ELECTRONCAPTURE] = sc44_q_ec;
  // the beta-plus decay releases Q_EC in total: the kinetic energy Q_EC - 2 m_e c^2 and the annihilation
  // energy 2 m_e c^2 of the positron
  nuclides.back().endecay_q[DECAYTYPE_BETAPLUS] = sc44_q_ec;
}

// add the nuclides with beta-minus decay data from betaminusdecays.txt
void read_betaminus_decaydata() {
  auto fbetaminus = istream_required("betaminusdecays.txt");
  std::string line;
  while (get_noncommentline(fbetaminus, line)) {
    // energies are averages per decay of the parent nuclide, summed over its decay branches, as
    // are the ENDF MF=8/MT=457 average decay energies they are taken from. Every nuclide added
    // here is given a beta-minus branching ratio of one, so the two conventions coincide unless
    // read_alpha_decaydata() later gives the nuclide a fractional branch, where it divides the
    // ratio back out. E_gamma covers X-rays as well as gamma rays, so it is not zero merely because
    // ENDF tabulates no spectrum for the nuclide. E_elec likewise covers conversion and Auger
    // electrons, but only where the branching ratio stays one: a nuclide that alphadecays.txt gives
    // a fractional beta-minus branch carries the beta continuum alone, because ELP sums the discrete
    // electrons over every branch and there is no branch to divide that by.
    // columns: # A, Z, Q[MeV], E_gamma[MeV], E_elec[MeV], E_neutrino[MeV], meanlife[s]
    int a = -1;
    int z = -1;
    double Q_betadecay_mev = 0.;
    double e_gamma_mev = 0.;
    double e_elec_mev = 0.;
    double e_neutrino = 0.;
    double tau_sec = 0.;
    if (!(std::stringstream(line) >> a >> z >> Q_betadecay_mev >> e_gamma_mev >> e_elec_mev >> e_neutrino >> tau_sec)) {
      fatal_crash("betaminusdecays.txt has an unreadable line '{}'", line);
    }
    if (Q_betadecay_mev > 0.) {
      if (nuc_exists(z, a)) {
        fatal_crash("betaminusdecays.txt: the nuclide Z={} A={} already has decay data", z, a);
      }
      nuclides.push_back({.z = z, .a = a, .meanlife = tau_sec});
      nuclides.back().branchprobs[DECAYTYPE_BETAMINUS] = 1.;
      nuclides.back().endecay_q[DECAYTYPE_BETAMINUS] = Q_betadecay_mev * MEV;
      nuclides.back().endecay_electron = e_elec_mev * MEV;
      nuclides.back().endecay_gamma = e_gamma_mev * MEV;
      if (!(e_elec_mev >= 0.)) {
        fatal_crash("betaminusdecays.txt gives the negative electron energy {:g} MeV for Z={} A={}", e_elec_mev, z, a);
      }
    }
  }
}

// add or update the nuclides with alpha decay data from alphadecays.txt (also ensures that He4
// exists as a decay product)
void read_alpha_decaydata() {
  auto falpha = istream_required("alphadecays.txt");
  std::string line;
  if (!nuc_exists(2, 4)) {
    nuclides.push_back({.z = 2, .a = 4, .meanlife = -1});
  }
  std::set<std::tuple<int, int>> seen_z_a{};
  while (get_noncommentline(falpha, line)) {
    // columns: # A, Z, branch_alpha, branch_beta, halflife[s], Q_total_alphadec[MeV], Q_total_betadec[MeV],
    // E_alpha[MeV], E_gamma[MeV], E_beta[MeV]
    int a = -1;
    int z = -1;
    double branch_alpha = 0.;
    double branch_beta = 0.;
    double halflife = 0.;
    double Q_alphadecay_mev = 0.;
    double Q_betadecay_mev = 0.;
    double e_alpha_mev = 0.;
    double e_gamma_mev = 0.;
    double e_beta_mev = 0.;
    if (!(std::stringstream(line) >> a >> z >> branch_alpha >> branch_beta >> halflife >> Q_alphadecay_mev >>
          Q_betadecay_mev >> e_alpha_mev >> e_gamma_mev >> e_beta_mev)) {
      fatal_crash("alphadecays.txt has an unreadable line '{}'", line);
    }

    const bool keeprow = ((branch_alpha > 0. || branch_beta > 0.) && halflife > 0.);
    if (keeprow) {
      // one row per nuclide: the branching ratios below are divided out of the tabulated energies
      // in place, so a second row for the same nuclide would apply that division twice
      if (seen_z_a.contains({z, a})) {
        fatal_crash("alphadecays.txt has more than one row for Z={} A={}", z, a);
      }
      seen_z_a.insert({z, a});
      const double tau_sec = halflife / std::numbers::ln2;
      int alphanucindex = -1;
      if (nuc_exists(z, a)) {
        alphanucindex = get_nucindex(z, a);
      } else {
        // The electron and gamma energies are only taken for a nuclide that this file introduces.
        // betaminusdecays.txt is read first and stays authoritative for a nuclide listed in both
        // (its E_elec agrees with the E_beta column here for every such nuclide anyway).
        nuclides.push_back({
            .z = z,
            .a = a,
            .meanlife = tau_sec,
            .endecay_electron = e_beta_mev * MEV,
            .endecay_gamma = e_gamma_mev * MEV,
        });
        alphanucindex = static_cast<int>(nuclides.size() - 1);
      }
      nuclides[alphanucindex].branchprobs[DECAYTYPE_BETAMINUS] = branch_beta;
      nuclides[alphanucindex].endecay_q[DECAYTYPE_BETAMINUS] = Q_betadecay_mev * MEV;
      nuclides[alphanucindex].branchprobs[DECAYTYPE_ALPHA] = branch_alpha;
      nuclides[alphanucindex].endecay_q[DECAYTYPE_ALPHA] = Q_alphadecay_mev * MEV;

      // The decay data files tabulate the particle energies as averages per decay of the parent
      // nuclide, so a branch taken by only a fraction of the decays contributes an energy that is
      // already scaled by that fraction. endecay_alpha and endecay_electron are instead averages
      // per decay of their own type, which is the convention of the hardcoded nuclides in
      // add_standard_nuclides() and the one the consumers assume when they multiply by
      // get_nuc_decaybranchprob(). Divide the branching ratio out here so it is applied once.
      // The gamma energy needs no such division: it is a single per-nuclide value covering all
      // branches at once, and is used without a branching factor.
      // A nuclide with no beta-minus branch keeps no electron energy, which drops the conversion
      // and Auger electrons that follow its alpha decay. Of the pure alpha emitters, U-235 leaves
      // the most of its Q value unaccounted for by E_alpha and E_gamma, 3.7% counting the recoil
      // nucleus and 2.0% without it, then Pa-231 and Ra-223. ENDF sums those electrons over all
      // branches, so there is no branch to attribute them to, and they cannot go into the gamma
      // energy without being transported as photons.
      nuclides[alphanucindex].endecay_alpha = (branch_alpha > 0.) ? (e_alpha_mev * MEV / branch_alpha) : 0.;
      nuclides[alphanucindex].endecay_electron =
          (branch_beta > 0.) ? (nuclides[alphanucindex].endecay_electron / branch_beta) : 0.;
    }
  }
}

// add the nuclides with spontaneous fission decay data from fissiondecays.txt
void read_spontfission_decaydata() {
  auto ffission = istream_required("fissiondecays.txt");
  std::string line;
  while (get_noncommentline(ffission, line)) {
    int z_in = -1;
    int a_in = -1;
    double q_fission_mev = 0.;
    double e_gamma_mev = 0.;
    double e_1_mev = 0.;
    double e_2_mev = 0.;
    double m1 = 0.;
    double m2 = 0.;
    double z1 = 0.;
    double z2 = 0.;
    double tau_sec = 0.;
    if (!(std::stringstream(line) >> a_in >> z_in >> q_fission_mev >> e_gamma_mev >> e_1_mev >> e_2_mev >> m1 >> m2 >>
          z1 >> z2 >> tau_sec)) {
      fatal_crash("fissiondecays.txt has an unreadable line '{}'", line);
    }
    if (nuc_exists(z_in, a_in)) {
      fatal_crash("fissiondecays.txt: the nuclide Z={} A={} already has decay data", z_in, a_in);
    }
    nuclides.push_back({.z = z_in, .a = a_in, .meanlife = tau_sec});
    nuclides.back().branchprobs[DECAYTYPE_SPONTFISSION] = 1.;
    nuclides.back().endecay_q[DECAYTYPE_SPONTFISSION] = q_fission_mev * MEV;
    // only the kinetic energy carried by the two fragments is deposited locally. The Q column of
    // this file happens to hold almost the same value, but E1 and E2 are the quantity itself.
    nuclides.back().endecay_fission = (e_1_mev + e_2_mev) * MEV;
    printlnlog("  added spontaneous fission nuclide: (Z={}){}{} meanlife {:.1e} [days]", z_in, get_elname(z_in), a_in,
               tau_sec / DAY);
  }
}

// read the fission product tables from fissionproducts_GEF_100keV.txt for the spontaneous
// fission nuclides that are in use
void read_fissionproduct_data() {
  auto ffission_products = istream_required("fissionproducts_GEF_100keV.txt");
  std::string line;
  while (get_noncommentline(ffission_products, line)) {
    int z_parent = -1;
    int a_parent = -1;
    if (!(std::stringstream(line) >> z_parent >> a_parent)) {
      fatal_crash("fissionproducts_GEF_100keV.txt has the unreadable parent line '{}'", line);
    }
    double num_neutrons = 0;
    int tablesize = 0;
    double q_fission_mev = 0.;
    if (!get_noncommentline(ffission_products, line)) {
      fatal_crash("fissionproducts_GEF_100keV.txt ends after the parent line of Z={} A={}", z_parent, a_parent);
    }
    if (!(std::stringstream(line) >> num_neutrons >> tablesize >> q_fission_mev) || tablesize < 0) {
      fatal_crash(
          "fissionproducts_GEF_100keV.txt: the parent Z={} A={} has the line '{}', but this line needs the neutron "
          "count, a table size of zero or more, and the Q value",
          z_parent, a_parent, line);
    }
    const int nucindex = get_nucindex_or_neg_one(z_parent, a_parent);
    const bool keep_table = (nucindex >= 0) && (nuclides[nucindex].branchprobs[DECAYTYPE_SPONTFISSION] > 0.);
    if (keep_table) {
      // This is the total energy released by the fission event, which is shared between the kinetic
      // energy of the fragments, the prompt neutrons, and the prompt gamma rays. Only the fragment
      // kinetic energy is deposited locally as heavy charged particles, so endecay_fission keeps the
      // value from fissiondecays.txt and only the total Q value is taken from this table.
      nuclides[nucindex].endecay_q[DECAYTYPE_SPONTFISSION] = q_fission_mev * MEV;
      nuclides[nucindex].fission_daughters.clear();
      nuclides[nucindex].fission_daughters.reserve(tablesize);
    }

    double daughter_yield_sum = 0.;
    for (int i = 0; i < tablesize; i++) {
      if (!get_noncommentline(ffission_products, line)) {
        fatal_crash("fissionproducts_GEF_100keV.txt ends after {} of the {} daughters of Z={} A={}", i, tablesize,
                    z_parent, a_parent);
      }
      if (keep_table) {
        int daughter_a = -1;
        int daughter_z = -1;
        double yieldpercent_before_neutron_emission = 0.;
        double yieldpercent = 0.;
        if (!(std::stringstream(line) >> daughter_a >> daughter_z >> yieldpercent_before_neutron_emission >>
              yieldpercent)) {
          fatal_crash("fissionproducts_GEF_100keV.txt: the parent Z={} A={} has the unreadable daughter line '{}'",
                      z_parent, a_parent, line);
        }
        // the table lists yields as a percentage per fission, so convert to the expected number of
        // these daughter nuclei produced per fission
        const double yield_per_fission = yieldpercent / 100.;
        nuclides[nucindex].fission_daughters.push_back({.z = daughter_z, .a = daughter_a, .yield = yield_per_fission});
        daughter_yield_sum += yield_per_fission;
      }
    }
    if (keep_table) {
      // the yields sum to the number of fragments produced per fission, which is two for the binary
      // fission of the tabulated nuclides. This also guards against a table in different units.
      // a NaN sum is also outside the range
      const bool yield_sum_near_two = (daughter_yield_sum > 1.9 && daughter_yield_sum < 2.1);
      if (!yield_sum_near_two) {
        fatal_crash(
            "fissionproducts_GEF_100keV.txt: the yields of Z={} A={} sum to {:g} nuclei for each fission, but the sum "
            "must be near 2",
            z_parent, a_parent, daughter_yield_sum);
      }
      nuclides[nucindex].decay_daughters_yield_sum = daughter_yield_sum;
    }
  }
}

// make sure that the input-specified nuclides and all decay daughters exist in the nuclide
// list, adding any missing ones as stable nuclides
void add_custom_and_daughter_nuclides(const std::span<const int> custom_zlist,
                                      const std::span<const int> custom_alist) {
  std::set<std::tuple<int, int>> nuclides_ensure_list{};

  // add any extra nuclides that were specified but not in the decay data files
  for (const auto [z, a] : std::views::zip(custom_zlist, custom_alist)) {
    nuclides_ensure_list.insert({z, a});
  }

  // ensure any daughters nuclides are included
  for (const auto& nuc : nuclides) {
    for (const auto& decaytype : all_decaytypes) {
      if (nuc.branchprobs[decaytype] > 0.) {
        for (const auto& daughter : decay_daughters_z_a_prob(nuc.z, nuc.a, decaytype)) {
          nuclides_ensure_list.insert({daughter.z, daughter.a});
        }
      }
    }
  }
  // the model gives the custom nuclides, and a radioactive nuclide without decay data does not decay
  std::string model_nuclides_without_decay_data;
  for (const auto [z, a] : std::views::zip(custom_zlist, custom_alist)) {
    if (!nuc_exists(z, a)) {
      model_nuclides_without_decay_data += std::format(" {}{}", get_elname(z), a);
    }
  }
  if (!model_nuclides_without_decay_data.empty()) {
    printlnlog("The model nuclides without decay data do not decay:{}", model_nuclides_without_decay_data);
  }

  // add any required nuclides (assume they are stable)
  for (const auto& [z, a] : nuclides_ensure_list) {
    if (!nuc_exists(z, a)) {
      nuclides.push_back({.z = z, .a = a, .meanlife = -1});
    }
  }
}

// consistency checks on the nuclide list: no duplicate nuclides, branching probabilities that
// sum to one for unstable nuclides, and decay energies present for every active decay type
void check_nuclide_data() {
  std::set<std::tuple<int, int>> seen_z_a{};
  for (const auto& nuc : nuclides) {
    assert_always(!seen_z_a.contains({nuc.z, nuc.a}));  // duplicate nuclide detected
    seen_z_a.insert({nuc.z, nuc.a});

    const auto branchprob_sum = std::ranges::fold_left(nuc.branchprobs, 0.0, std::plus{});
    if (branchprob_sum > 0.) {
      assert_always(nuc.meanlife > 0.);  // unstable nuclide has decay modes
      assert_always(std::abs(branchprob_sum - 1.) < 1e-3);  // branching ratios sum to 100%
    } else {
      assert_always(nuc.meanlife < 0.);  // stable nuclide has no decay modes
    }

    if (nuc.branchprobs[DECAYTYPE_BETAPLUS] > 0.) {
      assert_always(nuc.endecay_positron >= 0.);
      assert_always(nuc.endecay_q[DECAYTYPE_BETAPLUS] >= 0.);
    }
    if (nuc.branchprobs[DECAYTYPE_BETAMINUS] > 0.) {
      assert_always(nuc.endecay_electron >= 0.);
      assert_always(nuc.endecay_q[DECAYTYPE_BETAMINUS] >= 0.);
      // the mean kinetic energy carried away by the electron is a share of the decay energy, the
      // rest going to the neutrino and the gamma rays. The largest share in the current data is
      // Pb-210 at 0.62, whose Q value of 63.5 keV is small enough that the conversion electrons
      // dominate, so this has room to spare and would only fire if a branching ratio were divided
      // out of the tabulated energy more than once.
      assert_always(nuc.endecay_electron <= nuc.endecay_q[DECAYTYPE_BETAMINUS]);
    }
    if (nuc.branchprobs[DECAYTYPE_ALPHA] > 0.) {
      assert_always(nuc.endecay_alpha >= 0.);
      assert_always(nuc.endecay_q[DECAYTYPE_ALPHA] >= 0.);
      // Two-body kinematics gives the alpha particle a share (A-4)/A of whatever the gamma rays
      // leave of the Q value, so scaling back up by A/(A-4) has to recover most of it. The floor is
      // Rn-221 at 0.90, which is low only because its tabulated gamma energy is dominated by the
      // competing beta branch. A branching ratio left in the tabulated energy would land orders of
      // magnitude below this: it would put Fr-223 at 6e-5 of its Q value.
      assert_always((nuc.endecay_alpha * static_cast<double>(nuc.a) / (nuc.a - 4)) >
                    (0.85 * nuc.endecay_q[DECAYTYPE_ALPHA]));
      // and it cannot exceed the Q value either, since the alpha and the recoil are all the decay
      // has to give. The highest real row is Fr-221 at 1.0025, which is the precision of the
      // four-significant-figure energies, so 1% is the tolerance. This catches an E_alpha
      // normalised to a different branching ratio than the one in the branch column: Ac-227 was
      // tabulated against 1.419% rather than the 1.38% beside it, which left its alpha carrying
      // 5.09 MeV out of a 5.04 MeV decay.
      assert_always((nuc.endecay_alpha * static_cast<double>(nuc.a) / (nuc.a - 4)) <
                    (1.01 * nuc.endecay_q[DECAYTYPE_ALPHA]));
    }
    if (nuc.branchprobs[DECAYTYPE_SPONTFISSION] > 0.) {
      assert_always(nuc.endecay_fission >= 0.);
      assert_always(nuc.endecay_q[DECAYTYPE_SPONTFISSION] >= 0.);
      // the fragment kinetic energy is only part of the energy released by the fission, the rest
      // going to the prompt neutrons and gamma rays
      assert_always(nuc.endecay_fission <= nuc.endecay_q[DECAYTYPE_SPONTFISSION]);
    }
    assert_always(nuc.endecay_gamma >= 0.);
  }
}

}  // anonymous namespace

// add all nuclides and decays, and later trim any irrelevant ones (not connected to input-specified nuclei)
void init_nuclides(const std::span<const int> custom_zlist, const std::span<const int> custom_alist) {
  assert_always(custom_zlist.size() == custom_alist.size());

  add_standard_nuclides();

  // deliberately a copy, not a reference: the decay-data readers below add further nuclides
  // cppcheck-suppress redundantCopyLocalConst
  const auto standard_nuclides = nuclides;

  add_electroncapture_betaplus_nuclides();

  read_betaminus_decaydata();
  read_alpha_decaydata();
  read_spontfission_decaydata();
  read_fissionproduct_data();

  add_custom_and_daughter_nuclides(custom_zlist, custom_alist);

  check_nuclide_data();

  printlnlog("Number of nuclides before filtering: {}", std::ssize(nuclides));
  decaypaths = find_decaypaths(custom_zlist, custom_alist, standard_nuclides);
  abort_if_decaypath_has_duplicate_lambdas();
  filter_unused_nuclides(custom_zlist, custom_alist, standard_nuclides);

  // cache the chain-top and chain-end nuclide index of every decaypath, the He4 nuclide index, and the isotope
  // lists per atomic number (only after filter_unused_nuclides, which remaps the nuclide indices)
  decaypath_topnucindex.resize(decaypaths.size());
  std::ranges::transform(decaypaths, decaypath_topnucindex.begin(),
                         [](const auto& decaypath) { return decaypath.nucindex[0]; });
  decaypath_endnucindex.resize(decaypaths.size());
  std::ranges::transform(decaypaths, decaypath_endnucindex.begin(),
                         [](const auto& decaypath) { return decaypath.nucindex.back(); });
  he4_nucindex = get_nucindex_or_neg_one(2, 4);
  // filter_unused_nuclides() keeps He4 when any decay path takes an alpha decay step, so a negative
  // he4_nucindex here would silently drop the radiogenic He4 from update_abundances()
  assert_always(he4_nucindex >= 0 || !decaypaths_produce_he4());
  isotopes_of_z.assign(1 + std::ranges::max(nuclides | std::views::transform(&Nuclide::z)), {});
  for (int nucindex = 0; nucindex < std::ssize(nuclides); nucindex++) {
    isotopes_of_z[nuclides[nucindex].z].push_back({.a = nuclides[nucindex].a, .nucindex = nucindex});
  }
  for (auto& isotopes : isotopes_of_z) {
    std::ranges::sort(isotopes, {}, &ZIsotope::a);
  }

  printlnlog("Number of nuclides after filtering: {}", std::ssize(nuclides));

  const int maxdecaypathlength = std::ranges::fold_left(decaypaths, 0ZU, [](const auto maxlen, const auto& decaypath) {
    return std::max(maxlen, decaypath.nucindex.size());
  });

  printlnlog("Number of decay paths: {} (max length {})", get_num_decaypaths(), maxdecaypathlength);
  constexpr bool print_decaypaths = false;
  if (print_decaypaths) {
    for (int decaypathindex = 0; decaypathindex < get_num_decaypaths(); decaypathindex++) {
      printout_decaypath(decaypathindex);
    }
  }

  reserve_resize(alldecaytypes_is_used, DecayType::DECAYTYPE_COUNT);
  for (DecayType decaytype : all_decaytypes) {
    alldecaytypes_is_used[decaytype] = std::ranges::any_of(
        std::views::iota(0UZ, nuclides.size()),
        [decaytype](const auto nucindex) { return get_nuc_decaybranchprob(nucindex, decaytype) > 0.; });
  }

  // Read in data for gamma ray lines and make a list of them in energy order.
  gammapkt::init_gamma_data();

  if (globals::my_rank == 0 && !globals::simulation_continued_from_saved) {
    write_nuclides_list();
  }
}

[[nodiscard]] auto decaytype_is_used(const DecayType decaytype) -> bool {
  assert_testmodeonly(decaytype >= 0);
  assert_testmodeonly(decaytype < DecayType::DECAYTYPE_COUNT);
  return alldecaytypes_is_used[decaytype];
}

// get the decay energy per unit ejecta mass [erg/g] that a model cell releases over the time range of the given
// per-decaypath energy coefficients (each an energy per unit mass of that decaypath's chain-top nuclide)
auto get_modelcell_endecay_per_mass(const int nonemptymgi,
                                    const std::span<const double> energy_per_massoftopnuc_decaypath) -> double {
  assert_testmodeonly(std::ssize(energy_per_massoftopnuc_decaypath) == get_num_decaypaths());
  const auto mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  double endecay_per_mass = 0.;
  for (int decaypathindex = 0; decaypathindex < std::ssize(energy_per_massoftopnuc_decaypath); decaypathindex++) {
    endecay_per_mass += grid::get_modelinitnucmassfrac(mgi, decaypath_topnucindex[decaypathindex]) *
                        energy_per_massoftopnuc_decaypath[decaypathindex];
  }
  return endecay_per_mass;
}

// decay energy per unit mass of the chain-top nuclide [erg/(g of chain-top nuclide)] released by each decaypath
// during the simulation time [(tmodel if initial packets else tmin) to tmax]. Multiplying by a cell's initial
// mass fraction of the chain-top nuclide gives the decay energy per unit ejecta mass.
auto calc_energy_per_massoftopnuc_decaypath(const double lorentz_factor) -> std::vector<double> {
  const auto num_decaypaths = get_num_decaypaths();
  std::vector<double> fdecayed_tmin(num_decaypaths);
  std::vector<double> fdecayed_tmax(num_decaypaths);
  std::vector<double> energy_per_massoftopnuc(num_decaypaths);
  for (int decaypathindex = 0; decaypathindex < num_decaypaths; decaypathindex++) {
    fdecayed_tmin[decaypathindex] = calc_decaypath_unitfactor(decaypathindex, get_tdecaymin(), lorentz_factor, false);
    fdecayed_tmax[decaypathindex] = calc_decaypath_unitfactor(decaypathindex, globals::tmax, lorentz_factor, false);
    energy_per_massoftopnuc[decaypathindex] = get_decaypath_energy_per_massoftopnuc(
        decaypathindex, fdecayed_tmin[decaypathindex], fdecayed_tmax[decaypathindex]);
  }
  if constexpr (!USE_COMOVING_DENSITY_AND_PROPER_TIME) {
    // The Bateman sum is expensive, and sample_decaytime() gets the same two values for every packet. packet_init()
    // calls this function immediately before it places the pellets, so fill the cache here.
    decaypath_fdecayed_tmin = std::move(fdecayed_tmin);
    decaypath_fdecayed_tmax = std::move(fdecayed_tmax);
  }
  return energy_per_massoftopnuc;
}

// decay energy per unit mass of the chain-top nuclide [erg/(g of chain-top nuclide)] released by each decaypath
// between t_model and tstart, weighted for the adiabatic loss of the photon energy between the decay and tstart.
// A decay at t_decay keeps t_decay / tstart of its energy, the same law as update_pellet() applies to a pellet
// that decays before tmin. The snapshot energy q of the model file is not part of this: it already includes the
// losses before t_model.
auto calc_energy_per_massoftopnuc_decaypath_withexpansion(const double tstart, const double lorentz_factor)
    -> std::vector<double> {
  const auto num_decaypaths = get_num_decaypaths();
  std::vector<double> energy_per_massoftopnuc(num_decaypaths);
  for (int decaypathindex = 0; decaypathindex < num_decaypaths; decaypathindex++) {
    const auto& decaypath = decaypaths[decaypathindex];
    energy_per_massoftopnuc[decaypathindex] = decaypath.branchproduct *
                                              calc_decaypath_unitfactor(decaypathindex, tstart, lorentz_factor, true) *
                                              get_decaypath_lastdecayenergy(decaypath) / nucmass(decaypath.nucindex[0]);
    assert_always(std::isfinite(energy_per_massoftopnuc[decaypathindex]));
  }
  return energy_per_massoftopnuc;
}

namespace {
// From the mass fraction coefficients and the energy [erg] released per decay of each nuclide (decays happen at
// a rate of 1 / meanlife / nucmass per unit current mass fraction), build the power emitted per unit initial
// mass of each source nuclide [erg/s per gram of the source nuclide]. The dot product with a cell's initial
// nuclide mass fractions gives the cell's power per unit ejecta mass [erg/s/g], and with the initial nuclide
// masses [g] of the matter its power [erg/s]. Both are per unit of proper time.
auto calc_power_per_source_mass(const NucMassFracCoeffs& nuc_massfrac_coeffs, const auto& nucenergyperdecay)
    -> std::vector<double> {
  const auto num_nuclides = std::ssize(nuclides);
  assert_always(std::ssize(nuc_massfrac_coeffs.nuc_survivingfrac) == num_nuclides);

  // each nuclide's emitted power per unit mass of the nuclide currently present [erg/s/g] (needed again for the
  // decay path loop below), and the power from each nuclide's own surviving initial abundance
  auto power_per_currentmass = std::vector<double>(num_nuclides);
  auto power_per_source_mass = std::vector<double>(num_nuclides);
  for (int nucindex = 0; nucindex < num_nuclides; nucindex++) {
    const double meanlife = get_meanlife(nucindex);
    // with THERMAL_ENERGY_INPUT_FROM_FILES, the decays give no energy, so all analytic decay powers are zero
    power_per_currentmass[nucindex] = (meanlife > 0. && !THERMAL_ENERGY_INPUT_FROM_FILES)
                                          ? nucenergyperdecay(nucindex) / meanlife / nucmass(nucindex)
                                          : 0.;
    power_per_source_mass[nucindex] = power_per_currentmass[nucindex] * nuc_massfrac_coeffs.nuc_survivingfrac[nucindex];
  }

  // He4 is stable (zero power per mass), so the decaypath_he4_coeff contributions are not needed here
  for (int decaypathindex = 0; decaypathindex < get_num_decaypaths(); decaypathindex++) {
    power_per_source_mass[decaypath_topnucindex[decaypathindex]] +=
        power_per_currentmass[decaypath_endnucindex[decaypathindex]] *
        nuc_massfrac_coeffs.decaypath_endnuc_coeff[decaypathindex];
  }
  return power_per_source_mass;
}

// power emitted as kinetic energy of positrons, electrons, alpha particles, or fission fragments, per unit
// initial mass of each source nuclide [erg/s/g]
auto calc_particle_injection_power_per_mass(const NucMassFracCoeffs& nuc_massfrac_coeffs, const DecayType decaytype)
    -> std::vector<double> {
  return calc_power_per_source_mass(nuc_massfrac_coeffs, [decaytype](const int nucindex) {
    return nucdecayenergyparticle(nucindex, decaytype) * get_nuc_decaybranchprob(nucindex, decaytype);
  });
}

}  // anonymous namespace

// Analytic (Bateman-solution abundances and decay data, not Monte Carlo) emission powers for one point in
// time, used by the non-thermal deposition calculation. For each energy release channel (gamma-ray photons,
// and the kinetic energy of emitted positrons, electrons, alpha particles, and spontaneous fission fragments),
// the vector holds the channel's power per unit initial mass of each source nuclide [erg/s per gram of the
// source nuclide]. The dot product of a vector with a cell's initial nuclide mass fractions
// (get_modelcell_decaypower_per_mass) gives that cell's emission power per unit ejecta mass [erg/s/g].
[[nodiscard]] auto calc_ana_emission_power_per_mass(const NucMassFracCoeffs& nuc_massfrac_coeffs)
    -> AnaEmissionPowerPerMass {
  return {
      .gamma = calc_power_per_source_mass(nuc_massfrac_coeffs, nucdecayenergygamma),
      .positron = calc_particle_injection_power_per_mass(nuc_massfrac_coeffs, DECAYTYPE_BETAPLUS),
      .electron = calc_particle_injection_power_per_mass(nuc_massfrac_coeffs, DECAYTYPE_BETAMINUS),
      .alpha = calc_particle_injection_power_per_mass(nuc_massfrac_coeffs, DECAYTYPE_ALPHA),
      .spfission = calc_particle_injection_power_per_mass(nuc_massfrac_coeffs, DECAYTYPE_SPONTFISSION),
  };
}

// the total decay power of each decay type per unit initial mass of each source nuclide [erg/s/g], including
// the neutrino energy that the emission channels exclude (DECAYTYPE_NONE is left empty)
[[nodiscard]] auto calc_qdot_power_per_mass(const NucMassFracCoeffs& nuc_massfrac_coeffs)
    -> std::array<std::vector<double>, DECAYTYPE_COUNT> {
  auto qdot_power_per_mass = std::array<std::vector<double>, DECAYTYPE_COUNT>{};
  for (const auto decaytype : all_decaytypes) {
    qdot_power_per_mass[decaytype] = calc_power_per_source_mass(nuc_massfrac_coeffs, [decaytype](const int nucindex) {
      return nucdecayenergyqval(nucindex, decaytype) * get_nuc_decaybranchprob(nucindex, decaytype);
    });
  }
  return qdot_power_per_mass;
}

// a cell's decay power per unit ejecta mass [erg/s/g]: the dot product of the per-source-nuclide powers with
// the cell's initial nuclide mass fractions
[[nodiscard]] auto get_modelcell_decaypower_per_mass(const int nonemptymgi,
                                                     const std::span<const double> power_per_source_mass) -> double {
  assert_testmodeonly(std::ssize(power_per_source_mass) == std::ssize(nuclides));
  const auto mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  double power_per_mass = 0.;
  for (int source_nucindex = 0; source_nucindex < std::ssize(power_per_source_mass); source_nucindex++) {
    power_per_mass += power_per_source_mass[source_nucindex] * grid::get_modelinitnucmassfrac(mgi, source_nucindex);
  }
  assert_always(std::isfinite(power_per_mass) && power_per_mass >= 0.);
  return power_per_mass;
}

// total decay energy [erg] that will be released from all decay paths in the model from snapshot time until time
// infinity
auto get_global_etot_tmodel_tinf() -> double {
  double etot_tinf = 0.;
  for (const auto& decaypath : decaypaths) {
    const int nucindex_top = decaypath.nucindex[0];
    const int z_top = decaypath.z[0];
    const int a_top = decaypath.a[0];
    etot_tinf += (decaypath.branchproduct * grid::get_totmassnuclide_tmodel(z_top, a_top) / nucmass(nucindex_top) *
                  get_decaypath_lastdecayenergy(decaypath));
  }
  assert_always(std::isfinite(etot_tinf));
  // a model with only initial thermal energy has no decay energy
  assert_always(etot_tinf >= 0.);
  return etot_tinf;
}

// current mass fraction of every nuclide in one cell: the decay path and surviving-fraction coefficients
// applied to the cell's initial nuclide mass fractions, filled into the caller-provided buffer of
// get_num_nuclides() elements (which the caller can reuse across cells to avoid repeated heap allocations)
void calc_cell_nuc_massfracs(const int nonemptymgi, const NucMassFracCoeffs& nuc_massfrac_coeffs,
                             const std::span<double> massfracs) {
  const auto num_nuclides = std::ssize(nuclides);
  const auto num_decaypaths = get_num_decaypaths();
  assert_testmodeonly(std::ssize(massfracs) == num_nuclides);
  assert_testmodeonly(std::ssize(nuc_massfrac_coeffs.nuc_survivingfrac) == num_nuclides);
  assert_testmodeonly(std::ssize(nuc_massfrac_coeffs.decaypath_endnuc_coeff) == num_decaypaths);
  const auto mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);

  // start from each nuclide's own surviving initial abundance, then add the decay path contributions
  for (int nucindex = 0; nucindex < num_nuclides; nucindex++) {
    massfracs[nucindex] =
        nuc_massfrac_coeffs.nuc_survivingfrac[nucindex] * grid::get_modelinitnucmassfrac(mgi, nucindex);
  }
  for (int decaypathindex = 0; decaypathindex < num_decaypaths; decaypathindex++) {
    const double top_initmassfrac = grid::get_modelinitnucmassfrac(mgi, decaypath_topnucindex[decaypathindex]);
    massfracs[decaypath_endnucindex[decaypathindex]] +=
        nuc_massfrac_coeffs.decaypath_endnuc_coeff[decaypathindex] * top_initmassfrac;
    if (he4_nucindex >= 0) {
      massfracs[he4_nucindex] += nuc_massfrac_coeffs.decaypath_he4_coeff[decaypathindex] * top_initmassfrac;
    }
  }
}

// Update the element mass fractions of a cell from the decayed nuclide abundances, at the time of the coefficients of
// calc_nuc_massfrac_coeffs()
void update_abundances(const int nonemptymgi, const NucMassFracCoeffs& nuc_massfrac_coeffs) {
  const auto num_nuclides = std::ssize(nuclides);
  const auto nelements = get_nelements();

  // thread_local lets us reuse these allocations for every cell on each CPU thread
  THREADLOCALONHOST auto massfracs = std::vector<double>(num_nuclides);
  calc_cell_nuc_massfracs(nonemptymgi, nuc_massfrac_coeffs, massfracs);

  // the mass fraction sums of radioactive isotopes, and stable nuclei coming from other decays, for each element
  THREADLOCALONHOST auto elem_isomassfracsum = std::vector<double>(nelements);
  THREADLOCALONHOST auto elem_isomassfrac_on_nucmass_sum = std::vector<double>(nelements);
  std::ranges::fill(elem_isomassfracsum, 0.);
  std::ranges::fill(elem_isomassfrac_on_nucmass_sum, 0.);

  for (int nucindex = 0; nucindex < num_nuclides; nucindex++) {
    const int element = get_elementindex(get_nuc_z(nucindex));
    if (element >= 0) {
      elem_isomassfracsum[element] += massfracs[nucindex];
      elem_isomassfrac_on_nucmass_sum[element] += massfracs[nucindex] / nucmass(nucindex);
    }
  }

  for (int element = 0; element < nelements; element++) {
    const double otherstablemassfrac = grid::get_elem_untrackedstable_initmassfrac(nonemptymgi, element);
    const double isomassfracsum = elem_isomassfracsum[element] + otherstablemassfrac;
    const double isomassfrac_on_nucmass_sum = elem_isomassfrac_on_nucmass_sum[element] +
                                              (otherstablemassfrac / globals::elements[element].initstablemeannucmass);

    grid::set_elem_massfrac(nonemptymgi, element, static_cast<float>(isomassfracsum));
    const auto meanweight = static_cast<float>(isomassfracsum / isomassfrac_on_nucmass_sum);
    grid::set_element_meanweight(
        nonemptymgi, element,
        (std::isfinite(meanweight) && meanweight > 0.) ? meanweight : globals::elements[element].initstablemeannucmass);
  }
  // note: the caller must call grid::set_nnetot() for each cell after the cell densities have been updated
}

// the decay chain contribution of each decaypath's chain-top nuclide to the chain-end nuclide (and to He4 from
// alpha-terminated chains, with the chain end treated as stable so that every alpha decay through the last step
// of the chain is counted), plus the surviving fraction of each nuclide's own initial abundance.
// t_current is in the rest frame, and grid::get_lorentz_factor() converts its intervals to the proper time.
auto calc_nuc_massfrac_coeffs(const double t_current, const double lorentz_factor) -> NucMassFracCoeffs {
  const double proper_time_since_t_model = (t_current - grid::get_t_model()) / lorentz_factor;
  const auto num_nuclides = std::ssize(nuclides);
  const auto num_decaypaths = get_num_decaypaths();

  auto nuc_massfrac_coeffs = NucMassFracCoeffs{
      .decaypath_endnuc_coeff = std::vector<double>(num_decaypaths),
      .decaypath_he4_coeff = std::vector<double>(num_decaypaths, 0.),
      .nuc_survivingfrac = std::vector<double>(num_nuclides),
  };

  for (int decaypathindex = 0; decaypathindex < num_decaypaths; decaypathindex++) {
    const auto& decaypath = decaypaths[decaypathindex];
    const int nucindex_top = decaypath.nucindex[0];
    const int nucindex_end = decaypath.nucindex.back();

    nuc_massfrac_coeffs.decaypath_endnuc_coeff[decaypathindex] =
        decaypath.branchproduct * calculate_decaychain(1., decaypath.lambdas, proper_time_since_t_model, false) *
        nucmass(nucindex_end) / nucmass(nucindex_top);

    const auto last_decaytype = decaypath.decaytypes[decaypath.decaytypes.size() - 2];
    if (he4_nucindex >= 0 && last_decaytype == DecayType::DECAYTYPE_ALPHA && nucindex_end != he4_nucindex) {
      nuc_massfrac_coeffs.decaypath_he4_coeff[decaypathindex] =
          decaypath.branchproduct * calc_decaypath_unitfactor(decaypathindex, t_current, lorentz_factor, false) *
          nucmass(he4_nucindex) / nucmass(nucindex_top);
    }
  }

  for (int nucindex = 0; nucindex < num_nuclides; nucindex++) {
    const auto meanlife = get_meanlife(nucindex);
    const auto lambda = (meanlife > 0.) ? 1. / meanlife : 0.;
    nuc_massfrac_coeffs.nuc_survivingfrac[nucindex] = exp(-proper_time_since_t_model * lambda);
  }

  return nuc_massfrac_coeffs;
}

void output_isotopic_densities(std::ostream& estimators_file, const int nonemptymgi, const int element,
                               const std::span<const double> nuc_massfracs) {
  assert_testmodeonly(std::ssize(nuc_massfracs) == std::ssize(nuclides));
  const double rho = grid::get_rho(nonemptymgi);

  const int atomic_number = get_atomicnumber(element);
  if (atomic_number < std::ssize(isotopes_of_z)) {
    for (const auto& [nuc_a, nucindex] : isotopes_of_z[atomic_number]) {
      const double massfrac = nuc_massfracs[nucindex];
      if (massfrac > 0) {
        const double numberdens = massfrac / nucmass(nucindex) * rho;
        std::print(estimators_file, "  {}{}: {:9.3e}", get_elname(atomic_number), nuc_a, numberdens);
      }
    }
  }

  const double otherstablemassfrac = grid::get_elem_untrackedstable_initmassfrac(nonemptymgi, element);
  if (otherstablemassfrac > 0) {
    const double meannucmass = globals::elements[element].initstablemeannucmass;
    const double otherstable_numberdens = otherstablemassfrac / meannucmass * grid::get_rho(nonemptymgi);
    std::print(estimators_file, "  {}_otherstable: {:9.3e}", get_elname(atomic_number), otherstable_numberdens);
  }
  std::println(estimators_file, "");
}

void setup_radioactive_pellet(const double e_cmf_per_packet, const int nonemptymgi, Packet& pkt,
                              const std::span<const double> energy_per_massoftopnuc_decaypath_max_over_cells) {
  const auto sampled_decaypath =
      sample_decaypath(nonemptymgi, energy_per_massoftopnuc_decaypath_max_over_cells, get_rngstate(pkt));

  // initial cell energy selected
  if (!sampled_decaypath.has_value()) {
    pkt.prop_time = globals::tmin;
    pkt.tdecay = globals::tmin;
    pkt.type = TYPE_RADIOACTIVE_PELLET;
    pkt.e_cmf = e_cmf_per_packet;
    pkt.nu_cmf = e_cmf_per_packet / H;
    pkt.pellet_nucindex = -1;
    pkt.pellet_decaytype = -1;
    return;
  }

  const int decaypathindex = sampled_decaypath->decaypathindex;
  const double lorentz_factor = grid::get_lorentz_factor(nonemptymgi);

  // possibly allow decays before the first timestep
  const double tdecaymin = get_tdecaymin();

  if constexpr (UNIFORM_PELLET_ENERGIES) {
    pkt.tdecay = sample_decaytime(*sampled_decaypath, tdecaymin, globals::tmax, lorentz_factor, get_rngstate(pkt));
    pkt.e_cmf = e_cmf_per_packet;
  } else {
    // use uniform decay time distribution and scale the packet energies instead.
    // keeping the pellet decay rate constant will give better statistics at late times
    // when very little energy and few packets are released
    // NB: the interpolation endpoints are deliberately (tmax, tdecaymin) rather than the other way round.
    // The draw is uniform over [tdecaymin, tmax] either way; swapping them would change which decay time
    // each random number maps to, and hence every result.
    pkt.tdecay = std::lerp(globals::tmax, tdecaymin, rng_uniform(get_rngstate(pkt)));

    // scale the packet energy by the decay power at the sampled time relative to avgpower, the mean decay power
    // of this cell and decaypath over the time range
    const double avgpower = grid::get_modelinitnucmassfrac(grid::get_mgi_of_nonemptymgi(nonemptymgi),
                                                           decaypath_topnucindex[decaypathindex]) *
                            sampled_decaypath->energy_per_massoftopnuc / (globals::tmax - tdecaymin);
    assert_always(avgpower > 0.);
    pkt.e_cmf = e_cmf_per_packet * get_decaypath_power_per_ejectamass(decaypathindex, nonemptymgi, pkt.tdecay) /
                lorentz_factor / avgpower;
    assert_always(pkt.e_cmf >= 0);
  }

  pkt.type = TYPE_RADIOACTIVE_PELLET;

  // final decaying nuclide in the chain (one before the end, which is the daughter of the last decay)
  const auto pathlength = decaypaths[decaypathindex].nucindex.size();
  pkt.pellet_nucindex = decaypaths[decaypathindex].nucindex[pathlength - 2];
  pkt.pellet_decaytype = decaypaths[decaypathindex].decaytypes[pathlength - 2];

  const auto engamma = nucdecayenergygamma(pkt.pellet_nucindex);
  const auto enparticle = nucdecayenergyparticle(pkt.pellet_nucindex, static_cast<DecayType>(pkt.pellet_decaytype));

  pkt.originated_from_particlenotgamma = (rng_uniform(get_rngstate(pkt)) >= engamma / (engamma + enparticle));
  if (pkt.originated_from_particlenotgamma) {
    // particle emitted (positron, electron, alpha particle, or fission fragments)
    pkt.nu_cmf = enparticle / H;
  } else {
    // gamma ray emitted
    pkt.nu_cmf = gammapkt::choose_gamma_ray(pkt.pellet_nucindex, get_rngstate(pkt));
  }
}

}  // namespace decay
