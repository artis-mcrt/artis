// Main program of the sn3d simulation: time-dependent Monte Carlo radiative transfer for
// supernova and kilonova ejecta. Sets up the grid, packets, and MPI environment, then runs the
// timestep loop alternating update_grid() (solving temperatures, populations, and opacities
// from the previous timestep's estimators) with update_packets() (packet propagation), with
// periodic restart-file and output writing.

#include "sn3d.h"

#include <getopt.h>  // NOLINT(misc-include-cleaner): glibc declares getopt/optarg in bits/, no IWYU mapping to <getopt.h>
#include <sys/resource.h>
#include <unistd.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <format>
#include <functional>
#include <ios>
#include <iterator>
#include <limits>
#include <memory>
#include <print>
#include <regex>
#include <string>
#include <string_view>
#include <system_error>
#include <type_traits>

#ifdef STDPAR_ON
#include <ranges>
#endif
#include <span>
#include <vector>

#pragma clang unsafe_buffer_usage begin
#include <mpi.h>
#pragma clang unsafe_buffer_usage end

#include "artisoptions.h"
#include "atomic.h"
#include "chargetransfer.h"
#include "constants.h"
#include "decay.h"
#include "globals.h"
#include "grid.h"
#include "input.h"
#include "kpkt.h"
#include "macroatom.h"
#include "mpi_logging.h"
#include "nltepop.h"
#include "nonthermal.h"
#include "outputfilestream.h"
#include "packet.h"
#include "radfield.h"
#include "ratecoeff.h"
#include "rpkt.h"
#include "spectrum_lightcurve.h"
#include "stats.h"
#include "update_grid.h"
#include "update_packets.h"
#include "vpkt.h"

namespace {

std::chrono::steady_clock::time_point real_time_start;
std::chrono::steady_clock::time_point packet_propagation_start_time;
JobFolderOutputFile estimators_file;

struct CellCacheBacking {
  MPI_shared_array<double> cooling_contrib;
  MPI_shared_array<double> alllevels_pops;
  MPI_shared_array<double> alllevels_maprocessrates;
  MPI_shared_array<double> allmacroatomictransitions;
  MPI_shared_array<double> allcont_modified_departureratios;
  MPI_shared_array<double> allcont_stimfactor_edgepart;
  MPI_shared_array<double> allcont_nnlevel;
  MPI_shared_array<std::uint64_t> allcont_keepbits;
  MPI_shared_array<double> chi_ff_nnionpart;
  MPI_shared_array<double> allphixstargets_corrphotoioncoeff;
};
CellCacheBacking cellcache_backing{};

void setup_cellcache() {
  // When cellcache_singleslot is false, every non-empty cell gets its own persistent cache slot, shared by
  // all MPI ranks on the node. When it is true, each node rank gets a single reusable slot
  // (globals::cellcache[rank_in_node]) that is repopulated as its packets move between cells.
  const int num_cellcache_slots = cellcache_singleslot ? globals::node_nprocs : grid::get_nonempty_npts_model();
  reserve_resize(globals::cellcache, num_cellcache_slots);

  // per-cell sizes of each cache array
  const auto ncoolingterms = static_cast<size_t>(kpkt::ncoolingterms);
  const auto nincludedlevels = static_cast<size_t>(get_includedlevels());
  assert_always(globals::nbfcontinua >= 0);
  const auto nbfcontinua = static_cast<size_t>(globals::nbfcontinua);

  auto allphixstargetcount = 0ZU;
  auto chtransblocksize = 0ZU;
  for (int element = 0; element < get_nelements(); element++) {
    const int nions = get_nions(element);
    for (int ion = 0; ion < nions; ion++) {
      const int nlevels = get_nlevels(element, ion);

      for (int level = 0; level < nlevels; level++) {
        allphixstargetcount += get_nphixstargets(element, ion, level);

        const int ndowntrans = get_ndowntrans(element, ion, level);
        const int nuptrans = get_nuptrans(element, ion, level);
        chtransblocksize += ((2 * ndowntrans) + nuptrans);
      }
    }
  }
  assert_always(chtransblocksize <= std::numeric_limits<int>::max());

  const auto nslots = static_cast<size_t>(num_cellcache_slots);
  const auto maprocess_percell = nincludedlevels * MA_ACTION_COUNT;

  // one shared allocation per array, with a sub-range for each slot
  auto& backing = cellcache_backing;
  backing.cooling_contrib.allocate(static_cast<ptrdiff_t>(ncoolingterms * nslots));
  backing.alllevels_pops.allocate(static_cast<ptrdiff_t>(nincludedlevels * nslots));
  backing.alllevels_maprocessrates.allocate(static_cast<ptrdiff_t>(maprocess_percell * nslots));
  backing.allmacroatomictransitions.allocate(static_cast<ptrdiff_t>(chtransblocksize * nslots));
  backing.allcont_modified_departureratios.allocate(static_cast<ptrdiff_t>(nbfcontinua * nslots));
  backing.allcont_stimfactor_edgepart.allocate(static_cast<ptrdiff_t>(nbfcontinua * nslots));
  backing.allcont_nnlevel.allocate(static_cast<ptrdiff_t>(nbfcontinua * nslots));
  const auto nkeepwords = static_cast<size_t>(get_allcont_keepwordcount());
  backing.allcont_keepbits.allocate(static_cast<ptrdiff_t>(nkeepwords * nslots));
  backing.chi_ff_nnionpart.allocate(static_cast<ptrdiff_t>(nslots));
  backing.allphixstargets_corrphotoioncoeff.allocate(static_cast<ptrdiff_t>(allphixstargetcount * nslots));

  auto mem_usage_cellcache = 0ZU;
  for (int cellcachenum = 0; cellcachenum < num_cellcache_slots; cellcachenum++) {
    globals::CellCache& cacheslot = globals::cellcache[cellcachenum];

    // in multi-slot mode the slot index is the nonemptymgi (set here so that all node ranks agree on each
    // slot's cell even though the populate work is distributed); in single-slot mode the cell is not yet known
    cacheslot.nonemptymgi = cellcache_singleslot ? -1 : cellcachenum;

    const auto s = static_cast<size_t>(cellcachenum);
    cacheslot.cooling_contrib = backing.cooling_contrib.subspan(s * ncoolingterms, ncoolingterms);
    cacheslot.alllevels_pops = backing.alllevels_pops.subspan(s * nincludedlevels, nincludedlevels);
    cacheslot.alllevels_maprocessrates =
        backing.alllevels_maprocessrates.subspan(s * maprocess_percell, maprocess_percell);
    cacheslot.allmacroatomictransitions =
        backing.allmacroatomictransitions.subspan(s * chtransblocksize, chtransblocksize);
    cacheslot.allcont_modified_departureratios =
        backing.allcont_modified_departureratios.subspan(s * nbfcontinua, nbfcontinua);
    cacheslot.allcont_stimfactor_edgepart = backing.allcont_stimfactor_edgepart.subspan(s * nbfcontinua, nbfcontinua);
    cacheslot.allcont_nnlevel = backing.allcont_nnlevel.subspan(s * nbfcontinua, nbfcontinua);
    cacheslot.allcont_keepbits = backing.allcont_keepbits.subspan(s * nkeepwords, nkeepwords);
    cacheslot.chi_ff_nnionpart = backing.chi_ff_nnionpart.subspan(s, 1);
    cacheslot.allphixstargets_corrphotoioncoeff =
        backing.allphixstargets_corrphotoioncoeff.subspan(s * allphixstargetcount, allphixstargetcount);

    if (cellcache_singleslot && cellcachenum == globals::rank_in_node) {
      // the lazy mutex-guarded rate calculation is only used in single-slot mode, and each rank only
      // ever accesses its own slot
      cacheslot.cooling_contrib_locks.assign(static_cast<size_t>(get_includedions()), PaddedMutex{});
      cacheslot.allmacroatomictransitions_locks.assign(nincludedlevels, PaddedMutex{});

      for (size_t uniquelevelindex = 0; uniquelevelindex < nincludedlevels; uniquelevelindex++) {
        cacheslot.alllevels_maprocessrates[uniquelevelindex * MA_ACTION_COUNT] = -99.;
      }
    }

    if (cellcachenum == 0) {
      printlnlog("[info] mem_usage: cellcache coolinglist contribs for slot 0 occupies {:.3f} MB",
                 ncoolingterms * sizeof(double) / 1024. / 1024.);
      printlnlog("[info] mem_usage: cellcache macroatom stats for slot 0 occupies {:.3f} MB",
                 chtransblocksize * sizeof(double) / 1024. / 1024.);
      printlnlog("[info] mem_usage: cellcache for slot 0 occupies {:.3f} MB",
                 cacheslot.get_mem_usage() / 1024. / 1024.);
    }
    mem_usage_cellcache += cacheslot.get_mem_usage();
  }
  printlnlog("[info] mem_usage: cellcache for all {} slots occupies {:.3f} MB", num_cellcache_slots,
             mem_usage_cellcache / 1024. / 1024.);
}

void initialise_linelist_file() {
  if (globals::simulation_continued_from_saved) {
    // only write linelist.out on the first run
    return;
  }

  const auto time_start = std::chrono::steady_clock::now();
  // the file has tens of millions of rows, so zstd gets worker threads
  auto linelist_file = open_output_file("linelist.out", ZSTD_LEVEL_DEFAULT, 4);

  // with tens of millions of lines, per-value std::print calls to the stream are slow (each one re-checks whether
  // the stream is a terminal), so format each value with std::to_chars into a buffer and write large chunks
  std::string buffer = "#lambda_angstroms atomic_number ion_stage upperlevelindex lowerlevelindex\n";
  constexpr auto flushsize = 1UZ << 22U;
  buffer.reserve(flushsize + 128);
  const auto append_value = [&buffer](const auto value, const char separator) {
    std::array<char, 32> text{};
    const auto [textend, ec] = [&]() {
      if constexpr (std::is_floating_point_v<decltype(value)>) {
        // 9 significant digits are the full precision of a float32, which artistools uses for the wavelengths.
        // With 6 digits, the error is up to 0.05 Angstroms at 10000 Angstroms. That can change a wavelength label
        // that artistools rounds to the nearest Angstrom.
        return std::to_chars(text.data(), std::to_address(text.end()), value, std::chars_format::general, 9);
      } else {
        return std::to_chars(text.data(), std::to_address(text.end()), value);
      }
    }();
    assert_always(ec == std::errc{});
    buffer.append(text.data(), textend);
    buffer += separator;
  };

  // one row for each line, in lineindex order. The level indices start at 0 in each ion, as the level argument of
  // the functions in atomic.h
  for (int i = 0; i < globals::nlines; i++) {
    const int element = globals::linelist.elementindex[i];
    const int ion = globals::linelist.ionindex[i];
    const auto ionuniquelevelindexstart = get_ionuniquelevelindexstart(element, ion);
    append_value(1e8 * CLIGHT / globals::linelist.nu[i], ' ');  // vacuum wavelength [Angstroms]
    append_value(get_atomicnumber(element), ' ');
    append_value(get_ionstage(element, ion), ' ');
    append_value(globals::linelist.uniquelevelindex_upper[i] - ionuniquelevelindexstart, ' ');
    append_value(globals::linelist.uniquelevelindex_lower[i] - ionuniquelevelindexstart, '\n');
    if (buffer.size() >= flushsize) {
      linelist_file.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
      buffer.clear();
    }
  }

  linelist_file.write(buffer.data(), static_cast<std::streamsize>(buffer.size()));
  linelist_file.close();
  assert_always(!linelist_file.fail());  // e.g. a full disk
  printlnlog("wrote linelist.out with {} lines (took {:.1f} seconds)", globals::nlines,
             std::chrono::duration<double>(std::chrono::steady_clock::now() - time_start).count());
}

// the initial mass [g] of each nuclide in a model cell
[[nodiscard]] auto get_initial_nuclide_masses(const int nonemptymgi) -> std::vector<double> {
  const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);
  const double cellmass = grid::get_rho_tmin(mgi) * grid::get_modelcell_assocvolume_tmin(mgi);
  auto initial_nuclide_masses = std::vector<double>(decay::get_num_nuclides());
  for (int nucindex = 0; nucindex < decay::get_num_nuclides(); nucindex++) {
    initial_nuclide_masses[nucindex] = cellmass * grid::get_modelinitnucmassfrac(mgi, nucindex);
  }
  return initial_nuclide_masses;
}

void write_deposition_file() {
  const int my_rank = globals::my_rank;
  const int nts = globals::timestep;
  printlog("Calculating and writing deposition.out...");
  const auto time_write_deposition_file_start = std::chrono::steady_clock::now();

  // The analytic powers [erg/s] of the timestep, which are the comoving energy per rest-frame time
  auto& timestep = globals::timesteps[nts];
  const auto analytic_powers = std::array{
      &timestep.eps_positron_ana_power, &timestep.eps_electron_ana_power,
      &timestep.eps_alpha_ana_power,    &timestep.eps_spfission_ana_power,
      &timestep.qdot_betaminus,         &timestep.qdot_alpha,
      &timestep.qdot_spfission,         &timestep.qdot_total,
  };
  for (auto* const power : analytic_powers) {
    *power = 0.;
  }

  // Add the powers of the matter with the given initial mass of each nuclide [g] and the given
  // grid::get_lorentz_factor()
  const auto add_analytic_powers = [&timestep](const std::span<const double> initial_nuclide_masses,
                                               const double lorentz_factor) {
    const auto nuc_massfrac_coeffs = decay::calc_nuc_massfrac_coeffs(timestep.mid, lorentz_factor);
    const auto emission_power_per_mass = decay::calc_ana_emission_power_per_mass(nuc_massfrac_coeffs);
    const auto qdot_power_per_mass = decay::calc_qdot_power_per_mass(nuc_massfrac_coeffs);

    // a channel's analytic power [erg/s]: sum over the source nuclides of the emission rate per gram per unit initial
    // mass fraction [erg/s/g] times the initial mass of that nuclide [g]. The Lorentz factor converts the power from
    // the proper time to the rest-frame time.
    const auto total_power = [&](const std::vector<double>& power_per_source_mass) {
      double power = 0.;
      for (ptrdiff_t nucindex = 0; nucindex < std::ssize(power_per_source_mass); nucindex++) {
        power += power_per_source_mass[nucindex] * initial_nuclide_masses[nucindex];
      }
      return power / lorentz_factor;
    };

    timestep.eps_positron_ana_power += total_power(emission_power_per_mass.positron);
    timestep.eps_electron_ana_power += total_power(emission_power_per_mass.electron);
    timestep.eps_alpha_ana_power += total_power(emission_power_per_mass.alpha);
    timestep.eps_spfission_ana_power += total_power(emission_power_per_mass.spfission);
    timestep.qdot_betaminus += total_power(qdot_power_per_mass[decay::DECAYTYPE_BETAMINUS]);
    timestep.qdot_alpha += total_power(qdot_power_per_mass[decay::DECAYTYPE_ALPHA]);
    timestep.qdot_spfission += total_power(qdot_power_per_mass[decay::DECAYTYPE_SPONTFISSION]);
    for (const auto decaytype : decay::all_decaytypes) {
      timestep.qdot_total += total_power(qdot_power_per_mass[decaytype]);
    }
  };

  const int nstart_nonempty = grid::get_nstart_nonempty(my_rank);
  const int nonemptymgi_end = nstart_nonempty + grid::get_ndo_nonempty(my_rank);
  if constexpr (USE_COMOVING_DENSITY_AND_PROPER_TIME) {
    // each cell has its own proper time, so each rank adds the powers of its own cells
    for (int nonemptymgi = nstart_nonempty; nonemptymgi < nonemptymgi_end; nonemptymgi++) {
      add_analytic_powers(get_initial_nuclide_masses(nonemptymgi), grid::get_lorentz_factor(nonemptymgi));
    }
    for (auto* const power : analytic_powers) {
      MPI_Allreduce_safe(*power, MPI_SUM, MPI_COMM_WORLD);
    }
  } else {
    // All cells have the same proper time, so the total mass of each nuclide gives the powers of all cells. The masses
    // do not depend on the time, so only the first call calculates them.
    static const auto total_initial_nuclide_masses = [&] {
      auto total_masses = std::vector<double>(decay::get_num_nuclides(), 0.);
      for (int nonemptymgi = nstart_nonempty; nonemptymgi < nonemptymgi_end; nonemptymgi++) {
        std::ranges::transform(total_masses, get_initial_nuclide_masses(nonemptymgi), total_masses.begin(),
                               std::plus{});
      }
      MPI_Allreduce_safe(std::span{total_masses}, MPI_SUM, MPI_COMM_WORLD);
      return total_masses;
    }();
    add_analytic_powers(total_initial_nuclide_masses, 1.);
  }

  if (my_rank == 0) {
    const bool any_alpha_decay = decay::decaytype_is_used(decay::DECAYTYPE_ALPHA);
    const bool any_betaminus_decay = decay::decaytype_is_used(decay::DECAYTYPE_BETAMINUS);
    const bool any_fission = decay::decaytype_is_used(decay::DECAYTYPE_SPONTFISSION);

    // each deposition.out column after the timestep number: the header name paired with the function computing
    // the value for one timestep row, so that the header and the printed values cannot fall out of alignment
    struct DepositionColumn {
      const char* header = "";
      std::function<double(const globals::TimeStep&)> value;
      bool enabled = true;
    };
    const auto columns = std::vector<DepositionColumn>{
        {.header = "tmid_days", .value = [](const auto& ts) { return ts.mid / DAY; }},
        {.header = "tmid_s", .value = [](const auto& ts) { return ts.mid; }},
        {
            .header = "total_dep_Lsun",
            .value =
                [](const auto& ts) {
                  return (ts.gamma_dep + ts.positron_dep + ts.electron_dep + ts.alpha_dep + ts.spfission_dep_discrete) /
                         ts.width / LSUN;
                },
        },
        {
            .header = "gammadep_discrete_Lsun",
            .value = [](const auto& ts) { return ts.gamma_dep_discrete / ts.width / LSUN; },
        },
        {.header = "gammadep_Lsun", .value = [](const auto& ts) { return ts.gamma_dep / ts.width / LSUN; }},
        {.header = "positrondep_Lsun", .value = [](const auto& ts) { return ts.positron_dep / ts.width / LSUN; }},
        {.header = "eps_positron_ana_Lsun", .value = [](const auto& ts) { return ts.eps_positron_ana_power / LSUN; }},
        {
            .header = "elecdep_Lsun",
            .value = [](const auto& ts) { return ts.electron_dep / ts.width / LSUN; },
            .enabled = any_betaminus_decay,
        },
        {
            .header = "eps_elec_Lsun",
            .value = [](const auto& ts) { return ts.electron_emission / ts.width / LSUN; },
            .enabled = any_betaminus_decay,
        },
        {
            .header = "eps_elec_ana_Lsun",
            .value = [](const auto& ts) { return ts.eps_electron_ana_power / LSUN; },
            .enabled = any_betaminus_decay,
        },
        {
            .header = "alphadep_Lsun",
            .value = [](const auto& ts) { return ts.alpha_dep / ts.width / LSUN; },
            .enabled = any_alpha_decay,
        },
        {
            .header = "eps_alpha_Lsun",
            .value = [](const auto& ts) { return ts.alpha_emission / ts.width / LSUN; },
            .enabled = any_alpha_decay,
        },
        {
            .header = "eps_alpha_ana_Lsun",
            .value = [](const auto& ts) { return ts.eps_alpha_ana_power / LSUN; },
            .enabled = any_alpha_decay,
        },
        {
            .header = "eps_spfission_ana_Lsun",
            .value = [](const auto& ts) { return ts.eps_spfission_ana_power / LSUN; },
            .enabled = any_fission,
        },
        {.header = "eps_gamma_Lsun", .value = [](const auto& ts) { return ts.gamma_emission / ts.width / LSUN; }},
        {
            .header = "Qdot_betaminus_ana_erg/s/g",
            .value = [&](const auto& ts) { return ts.qdot_betaminus / grid::ejecta_mass; },
            .enabled = any_betaminus_decay,
        },
        {
            .header = "Qdotalpha_ana_erg/s/g",
            .value = [&](const auto& ts) { return ts.qdot_alpha / grid::ejecta_mass; },
            .enabled = any_alpha_decay,
        },
        {
            .header = "Qdotspfission_ana_erg/s/g",
            .value = [&](const auto& ts) { return ts.qdot_spfission / grid::ejecta_mass; },
            .enabled = any_fission,
        },
        {
            .header = "eps_erg/s/g",
            .value =
                [&](const auto& ts) {
                  return (ts.gamma_emission + ts.positron_emission + ts.electron_emission + ts.alpha_emission +
                          ts.spfission_dep_discrete) /
                         grid::ejecta_mass / ts.width;
                },
        },
        {.header = "Qdot_ana_erg/s/g", .value = [&](const auto& ts) { return ts.qdot_total / grid::ejecta_mass; }},
        {
            .header = "positrondep_discrete_Lsun",
            .value = [](const auto& ts) { return ts.positron_dep_discrete / ts.width / LSUN; },
        },
        {
            .header = "elecdep_discrete_Lsun",
            .value = [](const auto& ts) { return ts.electron_dep_discrete / ts.width / LSUN; },
            .enabled = any_betaminus_decay,
        },
        {
            .header = "alphadep_discrete_Lsun",
            .value = [](const auto& ts) { return ts.alpha_dep_discrete / ts.width / LSUN; },
            .enabled = any_alpha_decay,
        },
        {
            .header = "spfission_dep_discrete_Lsun",
            .value = [](const auto& ts) { return ts.spfission_dep_discrete / ts.width / LSUN; },
            .enabled = any_fission,
        },
    };

    auto dep_file = open_output_file("deposition.out.tmp");
    std::print(dep_file, "#ts");
    for (const auto& column : columns) {
      if (column.enabled) {
        std::print(dep_file, " {}", column.header);
      }
    }
    std::println(dep_file, "");

    for (int i = 0; i <= nts; i++) {
      const auto& ts = globals::timesteps[i];
      if (!any_alpha_decay) {
        assert_testmodeonly(ts.alpha_dep == 0.);
        assert_testmodeonly(ts.alpha_dep_discrete == 0.);
        assert_testmodeonly(ts.alpha_emission == 0.);
        assert_testmodeonly(ts.eps_alpha_ana_power == 0.);
        assert_testmodeonly(ts.qdot_alpha == 0.);
      }
      if (!any_betaminus_decay) {
        assert_testmodeonly(ts.electron_dep == 0.);
        assert_testmodeonly(ts.electron_dep_discrete == 0.);
        assert_testmodeonly(ts.electron_emission == 0.);
        assert_testmodeonly(ts.eps_electron_ana_power == 0.);
        assert_testmodeonly(ts.qdot_betaminus == 0.);
      }
      if (!any_fission) {
        assert_testmodeonly(ts.eps_spfission_ana_power == 0.);
        assert_testmodeonly(ts.qdot_spfission == 0.);
      }
      std::print(dep_file, "{}", i);
      for (const auto& column : columns) {
        if (column.enabled) {
          std::print(dep_file, " {:g}", column.value(ts));
        }
      }
      std::println(dep_file, "");
    }
    dep_file.close();
    assert_always(!dep_file.fail());  // e.g. a full disk

    // std::filesystem::rename replaces an existing target atomically, so one call is sufficient.
    // This saves one metadata operation on a network file system.
    std::error_code ec;
    const auto tmppath = output_filepath("deposition.out.tmp");
    const auto finalpath = output_filepath("deposition.out");
    remove_other_output_form("deposition.out");
    std::filesystem::rename(tmppath, finalpath, ec);
    if (ec) {
      fatal_crash("The rename of {} to {} failed: {}", tmppath, finalpath, ec.message());
    }

    // energy-conservation consistency check (log only): the cumulative deposition should not exceed the
    // cumulative decay emission by more than the Monte Carlo noise of the trajectory estimators allows
    double cumulative_emission = 0.;
    double cumulative_dep = 0.;
    for (int i = 0; i <= nts; i++) {
      cumulative_emission += globals::timesteps[i].gamma_emission + globals::timesteps[i].positron_emission +
                             globals::timesteps[i].electron_emission + globals::timesteps[i].alpha_emission +
                             globals::timesteps[i].spfission_dep_discrete;
      cumulative_dep += globals::timesteps[i].gamma_dep + globals::timesteps[i].positron_dep +
                        globals::timesteps[i].electron_dep + globals::timesteps[i].alpha_dep +
                        globals::timesteps[i].spfission_dep_discrete;
    }
    if (cumulative_emission > 0. && cumulative_dep > (1.2 * cumulative_emission)) {
      printlnlog(
          "[warning] energy conservation check: cumulative deposition {:g} [erg] exceeds cumulative decay emission "
          "{:g} [erg] by more than 20 percent, which is more than Monte Carlo noise should produce",
          cumulative_dep, cumulative_emission);
    }
  }

  const auto deposition_write_duration =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - time_write_deposition_file_start).count();
  printlnlog("took {:.1f} seconds", deposition_write_duration);
}

void write_timestep_file() {
  auto timestepfile = open_output_file("timesteps.out");
  std::print(timestepfile, "#timestep tstart_days tmid_days twidth_days\n");
  for (int n = 0; n < globals::ntimesteps; n++) {
    std::println(timestepfile, "{} {:g} {:g} {:g}", n, globals::timesteps[n].start / DAY,
                 globals::timesteps[n].mid / DAY, globals::timesteps[n].width / DAY);
  }
  timestepfile.close();
  assert_always(!timestepfile.fail());  // e.g. a full disk
}

void mpi_communicate_grid_properties() {
  const int nincludedions = get_includedions();
  const auto nelements = get_nelements();
  for (int root = 0; root < globals::nprocs; root++) {
    MPI_Barrier_allranks();

    int root_node_id = globals::node_id;
    MPI_Bcast_safe(root_node_id, root, MPI_COMM_WORLD);

    const ptrdiff_t root_ndo_nonempty = grid::get_ndo_nonempty(root);
    if (root_ndo_nonempty <= 0) {
      continue;
    }
    const ptrdiff_t root_nstart_nonempty = grid::get_nstart_nonempty(root);
    assert_always(root_nstart_nonempty >= 0);
    // the highest index accessed below is (nstart + ndo - 1), which must be a valid index
    assert_always((root_nstart_nonempty + root_ndo_nonempty - 1) < grid::get_nonempty_npts_model());

    if (USE_LUT_PHOTOION && globals::nbfcontinua_ground > 0) {
      MPI_Bcast_safe(std::span{globals::gammaestimator}.subspan(root_nstart_nonempty * globals::nbfcontinua_ground,
                                                                root_ndo_nonempty * globals::nbfcontinua_ground),
                     root, MPI_COMM_WORLD);
    }

    radfield::do_MPI_Bcast(root_nstart_nonempty, root_ndo_nonempty, root, root_node_id);

    nonthermal::nt_MPI_Bcast(root_nstart_nonempty, root_ndo_nonempty, root_node_id);

    MPI_Bcast_binned_opacities(root_nstart_nonempty, root_ndo_nonempty, root_node_id);

    MPI_Barrier_allranks();
    if (globals::rank_in_node == 0) {
      MPI_Bcast_safe(grid::rho_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::Te_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::TJ_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::TR_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::W_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::nne_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::nnetot_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::kappagrey_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::grey_depth_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      MPI_Bcast_safe(grid::thick_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                     globals::mpi_comm_internode);
      if constexpr (USE_MICROCLUMPING) {
        MPI_Bcast_safe(grid::clumpfactor_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                       globals::mpi_comm_internode);
      }

      if (USE_LUT_PHOTOION && globals::nbfcontinua_ground > 0) {
        assert_always(globals::corrphotoionrenorm.data() != nullptr);
        MPI_Bcast_safe(globals::corrphotoionrenorm.subspan(root_nstart_nonempty * globals::nbfcontinua_ground,
                                                           root_ndo_nonempty * globals::nbfcontinua_ground),
                       root_node_id, globals::mpi_comm_internode);
      }

      if (globals::total_nlte_levels > 0) {
        MPI_Bcast_safe(nltepops_allcells.subspan(root_nstart_nonempty * globals::total_nlte_levels,
                                                 root_ndo_nonempty * globals::total_nlte_levels),
                       root_node_id, globals::mpi_comm_internode);
      }

      if constexpr (grid::NLTE_TRACK_SOLUTION_RANGES) {
        // Rank 0 writes all solution ranges to the restart file.
        grid::do_MPI_Bcast_nlte_solution_ranges(root_nstart_nonempty, root_ndo_nonempty, root_node_id);
      }

      if constexpr (NLTE_TIME_DEPENDENT_FIRST_TIMESTEP.has_value()) {
        // rank 0 writes the solution times of every cell into the restart file
        MPI_Bcast_safe(solution_time_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty), root_node_id,
                       globals::mpi_comm_internode);
      }

      // the packets of every node read the k-packet energy factor of every cell
      MPI_Bcast_safe(kpkt::radiative_energy_factor_allcells.subspan(root_nstart_nonempty, root_ndo_nonempty),
                     root_node_id, globals::mpi_comm_internode);

      MPI_Bcast_safe(
          grid::elem_meanweight_allcells.subspan(root_nstart_nonempty * nelements, root_ndo_nonempty * nelements),
          root_node_id, globals::mpi_comm_internode);

      MPI_Bcast_safe(
          grid::elem_massfracs_allcells.subspan(root_nstart_nonempty * nelements, root_ndo_nonempty * nelements),
          root_node_id, globals::mpi_comm_internode);

      MPI_Bcast_safe(grid::ion_groundlevelpops_allcells.subspan(root_nstart_nonempty * nincludedions,
                                                                root_ndo_nonempty * nincludedions),
                     root_node_id, globals::mpi_comm_internode);

      MPI_Bcast_safe(grid::ion_partfuncts_allcells.subspan(root_nstart_nonempty * nincludedions,
                                                           root_ndo_nonempty * nincludedions),
                     root_node_id, globals::mpi_comm_internode);

      MPI_Bcast_safe(kpkt::ion_cooling_contribs_allcells.subspan(root_nstart_nonempty * nincludedions,
                                                                 root_ndo_nonempty * nincludedions),
                     root_node_id, globals::mpi_comm_internode);
    }

    MPI_Barrier_allranks();
  }

  MPI_Barrier_allranks();
}

void normalise_deposition_estimators(int nts) {
  const double dt = globals::timesteps[nts].width;
  const auto nprocs = globals::nprocs;

  globals::timesteps[nts].gamma_dep = 0.;
  globals::timesteps[nts].positron_dep = 0.;
  globals::timesteps[nts].electron_dep = 0.;
  globals::timesteps[nts].alpha_dep = 0.;

  for (int nonemptymgi = 0; nonemptymgi < grid::get_nonempty_npts_model(); nonemptymgi++) {
    const int mgi = grid::get_mgi_of_nonemptymgi(nonemptymgi);

    const double dV = grid::get_modelcell_assocvolume_tmin(mgi) * pow3(globals::timesteps[nts].mid / globals::tmin);

    // contribute the energy deposited (in erg) by each process in this cell to the timestep total
    globals::timesteps[nts].gamma_dep += globals::dep_estimator_gamma[nonemptymgi] / nprocs;
    globals::timesteps[nts].positron_dep += globals::dep_estimator_positron[nonemptymgi] / nprocs;
    globals::timesteps[nts].electron_dep += globals::dep_estimator_electron[nonemptymgi] / nprocs;
    globals::timesteps[nts].alpha_dep += globals::dep_estimator_alpha[nonemptymgi] / nprocs;

    // normalise the estimators to units of erg/s/cm^3
    const double estimator_normfactor = 1 / dV / dt / nprocs;

    globals::dep_estimator_gamma[nonemptymgi] *= estimator_normfactor;
    globals::dep_estimator_positron[nonemptymgi] *= estimator_normfactor;
    globals::dep_estimator_electron[nonemptymgi] *= estimator_normfactor;
    globals::dep_estimator_alpha[nonemptymgi] *= estimator_normfactor;

    assert_testmodeonly(globals::dep_estimator_gamma[nonemptymgi] >= 0.);
    assert_testmodeonly(std::isfinite(globals::dep_estimator_gamma[nonemptymgi]));
  }
}

void mpi_reduce_estimators(const int nts) {
  const int nonempty_npts_model = grid::get_nonempty_npts_model();
  radfield::reduce_estimators();
  MPI_Allreduce_safe(globals::ffheatingestimator, MPI_SUM, MPI_COMM_WORLD);
  if constexpr (!COLLISIONAL_HEATING_FROM_LEVELPOPS) {
    MPI_Allreduce_safe(globals::colheatingestimator, MPI_SUM, MPI_COMM_WORLD);
  }

  if (globals::nbfcontinua_ground > 0) {
    if constexpr (USE_LUT_PHOTOION) {
      MPI_Allreduce_safe(globals::gammaestimator, MPI_SUM, MPI_COMM_WORLD);
    }

    if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
      MPI_Allreduce_safe(globals::bfheatingestimator, MPI_SUM, MPI_COMM_WORLD);
    }
  }

  for (auto* const dep_estimator : {
           &globals::dep_estimator_gamma,
           &globals::dep_estimator_positron,
           &globals::dep_estimator_electron,
           &globals::dep_estimator_alpha,
       }) {
    assert_always(std::ssize(*dep_estimator) == nonempty_npts_model);
    MPI_Allreduce_safe(*dep_estimator, MPI_SUM, MPI_COMM_WORLD);
  }

  for (const auto timestep_sum : {
           &globals::TimeStep::gamma_dep_discrete,
           &globals::TimeStep::positron_dep_discrete,
           &globals::TimeStep::positron_emission,
           &globals::TimeStep::electron_dep_discrete,
           &globals::TimeStep::electron_emission,
           &globals::TimeStep::alpha_dep_discrete,
           &globals::TimeStep::alpha_emission,
           &globals::TimeStep::spfission_dep_discrete,
           &globals::TimeStep::gamma_emission,
       }) {
    MPI_Allreduce_safe(globals::timesteps[nts].*timestep_sum, MPI_SUM, MPI_COMM_WORLD);
    globals::timesteps[nts].*timestep_sum /= globals::nprocs;
  }

  // The estimators have been summed across all processes and distributed.
  // They will now be normalised independently on all processes.

  normalise_deposition_estimators(nts);
}

auto walltime_sufficient_for_timestep(const int nts, const int nts_prev, const int walltime_limit_seconds) -> bool {
  MPI_Barrier_allranks();
  // time is measured from just before packet propagation from one timestep to the next
  const auto walltime_propagation_and_grid_update_seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - packet_propagation_start_time).count();
  printlnlog("TIME: time between timesteps is {:.1f} seconds (measured packet prop of ts {} and update grid of ts {})",
             walltime_propagation_and_grid_update_seconds, nts_prev, nts);

  bool enough_walltime_for_timestep = true;
  if (walltime_limit_seconds > 0) {
    const auto walltime_used_seconds =
        std::chrono::duration_cast<std::chrono::seconds>(std::chrono::steady_clock::now() - real_time_start).count();
    const auto walltime_remaining_seconds = walltime_limit_seconds - walltime_used_seconds;
    printlnlog("TIMED_RESTARTS: Used {} of {} seconds of wall time.", walltime_used_seconds, walltime_limit_seconds);

    // the wall time to stop cleanly after the next timestep. The last requested timestep also writes the
    // emission, absorption, and direction bin files and the packet files.
    const bool is_last_requested_timestep = (nts == globals::timestep_finish - 1);
    const double shutdown_offset_seconds = is_last_requested_timestep ? 900. : 120.;

    enough_walltime_for_timestep = (walltime_remaining_seconds >=
                                    ((1.5 * walltime_propagation_and_grid_update_seconds) + shutdown_offset_seconds));

    // communicate whatever decision the rank 0 process decided, just in case they differ
    MPI_Bcast_safe(enough_walltime_for_timestep, 0, MPI_COMM_WORLD);
    if (enough_walltime_for_timestep) {
      printlnlog(
          "TIMED_RESTARTS: sn3d continues. The remaining time {} s is at least 1.5 times the time {:.1f} s of "
          "the last packet propagation and grid update, plus the shutdown offset {:.0f} s.",
          walltime_remaining_seconds, walltime_propagation_and_grid_update_seconds, shutdown_offset_seconds);
    } else {
      printlnlog(
          "TIMED_RESTARTS: sn3d stops. The remaining time {} s is less than 1.5 times the time {:.1f} s of the "
          "last packet propagation and grid update, plus the shutdown offset {:.0f} s.",
          walltime_remaining_seconds, walltime_propagation_and_grid_update_seconds, shutdown_offset_seconds);
    }
  }
  return enough_walltime_for_timestep;
}

void save_grid_and_packets(const int nts, std::vector<Packet>& packets) {
  MPI_Barrier_allranks();

  const auto time_write_packets_file_start = std::chrono::steady_clock::now();

  if constexpr (!KEEP_ESCAPED_GAMMAS) {
    std::erase_if(packets, [](const Packet& pkt) { return pkt.type == TYPE_ESCAPE && pkt.escape_type == TYPE_GAMMA; });
  }

  // save packet state at start of current timestep (before propagation)
  write_packet_restart_file(nts, packets);

  vpkt::write_timestep(nts, false);

  const auto time_write_packets_finished_thisrank = std::chrono::steady_clock::now();

  MPI_Barrier_allranks();

  const auto timenow = std::chrono::steady_clock::now();
  const auto packets_write_time =
      std::chrono::duration<double>(time_write_packets_finished_thisrank - time_write_packets_file_start).count();
  const auto packets_wait_time = std::chrono::duration<double>(timenow - time_write_packets_finished_thisrank).count();
  const auto packets_total_time = std::chrono::duration<double>(timenow - time_write_packets_file_start).count();

  printlnlog("timestep {}: finished writing the packet restart file (took {:.1f}s, waited {:.1f}s, total {:.1f}s)", nts,
             packets_write_time, packets_wait_time, packets_total_time);

  if (globals::my_rank == 0) {
    grid::write_grid_restart_data(nts);
    update_parameterfile(nts);
  }

  // wait until every process writes its new packets files, then delete the old set
  MPI_Barrier_allranks();

  if (globals::my_rank == 0) {
    const auto filename_prev_gridsave = std::format("gridsave_ts{}.tmp", nts - 1);
    if (std::filesystem::remove(filename_prev_gridsave)) {
      printlnlog("deleted {}", filename_prev_gridsave);
    }
  }

  // delete temp packets files from previous timestep now that all restart data for the new timestep is available
  const auto filename_prev_packetstmp = std::format("packets_{:04d}_ts{:d}.tmp", globals::my_rank, nts - 1);
  if (std::filesystem::remove(filename_prev_packetstmp)) {
    printlnlog("deleted {}", filename_prev_packetstmp);
  }

  vpkt::remove_temp_vpkt_file(nts - 1, globals::my_rank);
}

void zero_estimators() {
  radfield::zero_estimators();

  std::ranges::fill(globals::ffheatingestimator, 0.);
  std::ranges::fill(globals::colheatingestimator, 0.);
  std::ranges::fill(globals::dep_estimator_gamma, 0.);
  std::ranges::fill(globals::dep_estimator_positron, 0.);
  std::ranges::fill(globals::dep_estimator_electron, 0.);
  std::ranges::fill(globals::dep_estimator_alpha, 0.);

  if constexpr (USE_LUT_PHOTOION) {
    if (globals::nbfcontinua_ground > 0) {
      std::ranges::fill(globals::gammaestimator, 0.);
    }
  }

  if constexpr (USE_ION_BFHEATING_ESTIMATORS) {
    if (globals::nbfcontinua_ground > 0) {
      std::ranges::fill(globals::bfheatingestimator, 0.);
    }
  }
}

auto do_timestep(const int nts, std::vector<Packet>& packets, const int walltime_limit_seconds) -> bool {
  bool enough_walltime_for_timestep = true;
  const int nts_prev = (nts == 0) ? nts : nts - 1;
  if (globals::simulation_continued_from_saved && (nts == globals::timestep_initial)) {
    read_packet_restart_file(nts, packets);
  }

  // Some counters on pkt-actions need to be reset to do statistics
  stats::pkt_action_counters_reset();

  // Update the matter quantities in the grid for the new timestep.

  update_grid(estimators_file, nts, nts_prev, real_time_start);

  const auto sys_time_start_communicate_grid = std::chrono::steady_clock::now();

  // Each process has now updated its own set of cells. The results now need to be communicated between processes.
  mpi_communicate_grid_properties();

  const auto communicate_grid_duration =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - sys_time_start_communicate_grid).count();
  printlnlog("timestep {}: time after grid properties have been communicated (took {:.1f} seconds)", nts,
             communicate_grid_duration);

  // If this is not the first timestep of this sn3d run,
  // write out a snapshot of the grid properties for further restarts and update input.txt accordingly
  if (((nts - globals::timestep_initial) != 0)) {
    save_grid_and_packets(nts, packets);
    // a run always attempts its first timestep without a wall time check
    enough_walltime_for_timestep = walltime_sufficient_for_timestep(nts, nts_prev, walltime_limit_seconds);
  }
  packet_propagation_start_time = std::chrono::steady_clock::now();

  // set all the estimators to zero before the packets move. This runs after update_grid(), because
  // update_grid() reads the estimators of the previous timestep.
  zero_estimators();

  if (enough_walltime_for_timestep) {
    // Now process the packets.

    update_packets(nts, packets);
    macroatom_write_timestep_text();

    // All the processes have their own versions of the estimators for this timestep now.
    // Since these are going to be needed in the next timestep, we will gather all the
    // estimators together now, sum them, and distribute the results

    const auto time_communicate_estimators_start = std::chrono::steady_clock::now();
    mpi_reduce_estimators(nts);

    const auto communicate_estimators_duration =
        std::chrono::duration<double>(std::chrono::steady_clock::now() - time_communicate_estimators_start).count();
    printlnlog("timestep {}: time after estimators have been communicated (took {:.1f} seconds)", nts,
               communicate_estimators_duration);

    write_deposition_file();

    const std::array packets_of_this_rank{std::span<const Packet>{packets}};
    write_light_curves_and_spectra(nts, packets_of_this_rank);

    printlnlog("During timestep {} on MPI process {}, {} pellets decayed and {} packets escaped. (t={:g} [d])", nts,
               globals::my_rank, globals::timesteps[nts].pellet_decays, stats::get_counter(stats::Counter::PKTESCAPES),
               globals::timesteps[nts].mid / DAY);

    if constexpr (VPKT_ON) {
      printlnlog("During timestep {} on MPI process {}, {} virtual packets were generated and {} escaped.", nts,
                 globals::my_rank, vpkt::nvpkt_created,
                 vpkt::nvpkt_esc_from_rpkt + vpkt::nvpkt_esc_from_kpkt + vpkt::nvpkt_esc_from_macroatom);
      printlnlog(
          "{} virtual packets came from an electron scattering event, {} from a thermal emission and {} from a "
          "macro-atom deactivation or a line scattering.",
          vpkt::nvpkt_esc_from_rpkt, vpkt::nvpkt_esc_from_kpkt, vpkt::nvpkt_esc_from_macroatom);

      vpkt::nvpkt_created = 0;
      vpkt::nvpkt_esc_from_rpkt = 0;
      vpkt::nvpkt_esc_from_kpkt = 0;
      vpkt::nvpkt_esc_from_macroatom = 0;
    }

    if (nts == (globals::timestep_finish - 1)) {
      const auto filename = std::format("packets/packets{:02d}_{:04d}.out", 0, globals::my_rank);
      write_text_packets(filename, packets);

      vpkt::write_timestep(nts, true);

      const auto after_final_packets_write =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - real_time_start).count();
      printlnlog("time after write final packets file (tstart + {:.1f} seconds)", after_final_packets_write);
    }
  }
  return !enough_walltime_for_timestep;
}

// A new simulation removes the output files, the restart files, and the job folders of the previous simulation.
// The patterns are those of scripts/clean.sh, without the files that can belong to the current job
// (slurm-*.out, machine.file.*, and core.*).
void remove_previous_simulation_files() {
  const std::regex generated_name{
      R"((gridsave|packets|vspecpol|vpackets|vpkt_grid).*\.tmp|input(-newrun)?\.txt\.tmp|.*\.out(\..*)?|)"
      R"(output_[0-9]+-[0-9]+\.txt(\.zst|\.gz|\.xz)?|)"
      R"(exspec.*\.txt.*|job_from_ts[0-9]+|packets|vspecpol|vpackets|vpkt_grid|speclc_angle_res|)"
      R"(bflist\.dat|ratecoeff\.dat|line_list\.txt|syn_dir\.txt|logfiles\.tar.*|out\.txt(\.zst)?|inputcheck)"};
  // Older job scripts made a job folder with the name of the Slurm job ID, e.g. 12411848.slurm. A symlink of this name
  // also goes, also if its target is missing. remove_all() removes the symlink but not its target. A file such as the
  // submission script submit.slurm does not match, so it stays.
  const std::regex legacy_slurm_jobfolder_name{R"([0-9]+\.slurm)"};
  std::vector<std::filesystem::path> paths_to_remove;
  std::error_code ec;
  for (const auto& entry : std::filesystem::directory_iterator(".", ec)) {
    const auto name = entry.path().filename().string();
    std::error_code entry_type_ec;
    const bool is_legacy_slurm_jobfolder_or_symlink =
        std::regex_match(name, legacy_slurm_jobfolder_name) &&
        (entry.is_symlink(entry_type_ec) || entry.is_directory(entry_type_ec));
    if ((std::regex_match(name, generated_name) && !(name.starts_with("slurm-") && name.ends_with(".out"))) ||
        is_legacy_slurm_jobfolder_or_symlink) {
      paths_to_remove.push_back(entry.path());
    }
  }
  if (ec) {
    fatal_crash("could not list the model folder: {}", ec.message());
  }
  for (const auto& path : paths_to_remove) {
    std::filesystem::remove_all(path, ec);
    // a file of the previous simulation that stays, e.g. an open file on NFS, would mix with the new output
    if (ec) {
      fatal_crash("could not remove '{}' of the previous simulation: {}", path.string(), ec.message());
    }
  }
}

// Create the job folder, which gets its name from the start timestep of the job. Make an output_0-0.txt symlink in
// the model folder that points to the rank-0 log of the current job. Then tail -f output_0-0.txt works.
void setup_jobfolder() {
  const auto* const linkname = "output_0-0.txt";

  const auto [timestep_initial, simulation_continued_from_saved] = read_start_timestep_and_continue_flag();
  globals::jobfolder = std::format("job_from_ts{:04d}", timestep_initial);

  if (globals::my_rank == 0 && !simulation_continued_from_saved) {
    remove_previous_simulation_files();
  }

  if (globals::my_rank == 0) {
    std::error_code ec;
    std::filesystem::create_directories(globals::jobfolder, ec);
    if (ec) {
      fatal_crash("could not create the job folder '{}': {}", globals::jobfolder, ec.message());
    }
    // the final packet files of each job go into these folders
    for (const auto* const foldername : {"packets", "vpackets", "vspecpol", "vpkt_grid"}) {
      if (!VPKT_ON && std::string_view(foldername) != "packets") {
        continue;
      }
      std::filesystem::create_directories(foldername, ec);
      if (ec) {
        fatal_crash("could not create the folder '{}': {}", foldername, ec.message());
      }
    }

    // clear out per-rank output files (and any leftover log symlink) from a previous run of this folder, so
    // that e.g. a rerun with fewer ranks does not leave a mixture of new estimator files and stale ones from
    // ranks that no longer exist. The loop also removes the combined files, e.g. estimators_allranks.out, and the
    // parquet caches that artistools makes from the estimator files, so that no stale copy stays beside the new
    // files. The loop removes only exact matches of these filenames.
    for (const auto& entry : std::filesystem::directory_iterator(globals::jobfolder, ec)) {
      const auto filename = entry.path().filename().string();
      // a stale file that stays would mix with the new output, thus a failed removal stops the run
      if ((is_rank_outfile_name(filename) || is_allranks_outfile_or_cache_name(filename)) &&
          !std::filesystem::remove(entry.path(), ec) && ec) {
        fatal_crash("could not remove '{}' from the job folder: {}", entry.path().string(), ec.message());
      }
    }

    // the simulation continues without the log symlink, so a failure gives only a warning
    const auto linktarget = get_jobfolder_filepath(linkname);
    std::filesystem::remove(linkname, ec);
    std::filesystem::create_symlink(linktarget, linkname, ec);
    if (ec) {
      // the log files are not open yet, so the warning goes to the standard error stream
      std::println(stderr, "[warning] could not create symlink '{}' to '{}': {}", linkname, linktarget, ec.message());
    }
  }
  // the folder must exist before any rank opens its log file there
  MPI_Barrier_allranks();
}

// An input check works in the folder inputcheck of the model folder, so that it changes no other file there.
void enter_inputcheck_folder() {
  const auto* const foldername = "inputcheck";
  std::error_code ec;
  if (globals::my_rank == 0) {
    std::filesystem::remove_all(foldername, ec);
    if (!ec) {
      std::filesystem::create_directory(foldername, ec);
    }
    if (ec) {
      fatal_crash("could not make an empty folder '{}': {}", foldername, ec.message());
    }
    std::println("input check: sn3d writes into the folder '{}' and changes no other file of the model folder",
                 foldername);
  }
  MPI_Barrier_allranks();
  std::filesystem::current_path(foldername, ec);
  if (ec) {
    fatal_crash("could not change to the folder '{}': {}", foldername, ec.message());
  }
  globals::path_to_modelfolder = "../";
}

// Write the range of the arrival times that have the light of all the ejecta, for a run that stops at the requested
// stop timestep. An escaped packet has the arrival time t_escape - (pos . dir) / c, and artistools uses this range.
void print_arrival_time_range(const std::vector<double>& spectrum_times_days) {
  const double escape_surface_speed_on_c = grid::get_escape_surface_speed_max() / CLIGHT_PROP;
  // a packet that moves to the observer from the far side of the escape surface at tmin has this arrival time
  const double arrival_time_first = globals::tmin * (1. + escape_surface_speed_on_c);
  // a packet that escapes at the stop time from the near side of the escape surface has this arrival time
  const double time_of_stop = globals::timesteps[globals::timestep_finish].start;
  const double arrival_time_last = time_of_stop * (1. - escape_surface_speed_on_c);
  if (arrival_time_first <= arrival_time_last) {
    std::println(
        "input check: the arrival times from {:.2f} to {:.2f} days have the light of all the ejecta, for a run that "
        "stops before timestep {} at {:.2f} days.",
        arrival_time_first / DAY, arrival_time_last / DAY, globals::timestep_finish, time_of_stop / DAY);
  } else {
    std::println(
        "input check: no arrival time has the light of all the ejecta, for a run that stops before timestep {} at "
        "{:.2f} days. The light travel time across the escape surface is longer than the time range.",
        globals::timestep_finish, time_of_stop / DAY);
  }
  for (const double spectrum_time_days : spectrum_times_days) {
    const double spectrum_time = spectrum_time_days * DAY;
    if (spectrum_time < globals::tmin || spectrum_time >= globals::tmax) {
      std::println("input check: the time {} days is outside the timesteps of the model, from {:.2f} to {:.2f} days.",
                   spectrum_time_days, globals::tmin / DAY, globals::tmax / DAY);
      continue;
    }
    // the last entry of the table starts at tmax, so the search also finds the last timestep
    const auto timestep_after =
        std::ranges::upper_bound(globals::timesteps, spectrum_time, {}, &globals::TimeStep::start);
    const auto& spectrum_timestep = *std::prev(timestep_after);
    const double spectrum_timestep_end = spectrum_timestep.start + spectrum_timestep.width;
    std::string coverage = "It has the light of all the ejecta.";
    if (spectrum_timestep.start < arrival_time_first || spectrum_timestep_end > arrival_time_last) {
      coverage = "It does not have the light of all the ejecta.";
      if (spectrum_timestep.start < arrival_time_first) {
        coverage += std::format(" For this spectrum, the simulation must start at {:.2f} days or earlier.",
                                spectrum_timestep.start / (1. + escape_surface_speed_on_c) / DAY);
      }
      if (spectrum_timestep_end > arrival_time_last) {
        // with FORCE_SPHERICAL_ESCAPE_SURFACE, the limit of the escape surface speed can be at or above c
        coverage += (escape_surface_speed_on_c < 1.)
                        ? std::format(" For this spectrum, the run must stop at {:.2f} days or later.",
                                      spectrum_timestep_end / (1. - escape_surface_speed_on_c) / DAY)
                        : " The limit of the escape surface speed is at or above the speed of light, so no stop "
                          "time gives this spectrum.";
      }
    }
    std::println("input check: the spectrum at {} days is the spectrum of timestep {}, from {:.2f} to {:.2f} days. {}",
                 spectrum_time_days, timestep_after - globals::timesteps.begin() - 1, spectrum_timestep.start / DAY,
                 spectrum_timestep_end / DAY, coverage);
  }
}

void print_options_help(std::FILE* stream, const char* progname) {
  std::println(stream, "Usage: {} [-c [-t SPECTRUMTIMEDAYS]...] [-w WALLTIMELIMITHOURS] [-h] [--version]", progname);
  std::println(stream, "  -c                     check the input files in the folder inputcheck, and run no timestep");
  std::println(stream, "  -t SPECTRUMTIMEDAYS    with -c, report if the spectrum at this time [days] has the light of");
  std::println(stream, "                         all the ejecta");
  std::println(stream, "  -w WALLTIMELIMITHOURS  finish cleanly (writing restart files) before this much wall time");
  std::println(stream, "  -h, --help             print this help and exit");
  std::println(stream, "  --version              print the git version, the preset, and the compiler, and exit");
}

// Every rank reads the same command line, so every rank stops here. Only rank 0 writes the message.
[[noreturn]] void stop_for_command_line_error(const char* progname, const std::string_view message) {
  if (globals::my_rank == 0) {
    std::println(stderr, "[error] {}", message);
    print_options_help(stderr, progname);
  }
  MPI_Finalize();
  std::exit(EXIT_FAILURE);  // NOLINT(concurrency-mt-unsafe)
}

struct CommandLineOptions {
  bool check_inputs_only{false};
  std::vector<double> spectrum_times_days;
  int walltime_limit_seconds{-1};
  std::string walltime_limit_hours_str;
};

auto parse_command_line(const int argc, char* const* argv) -> CommandLineOptions {
  CommandLineOptions options;
#pragma clang unsafe_buffer_usage begin
  const auto arguments = std::span(argv, static_cast<size_t>(argc));
#pragma clang unsafe_buffer_usage end
  const char* const progname = arguments[0];
  // a value outside the range of the characters of the short options
  constexpr int version_option = 256;
  const std::array long_options{
      // NOLINTNEXTLINE(misc-include-cleaner)
      option{.name = "help", .has_arg = no_argument, .flag = nullptr, .val = 'h'},
      option{.name = "version", .has_arg = no_argument, .flag = nullptr, .val = version_option},
      option{.name = nullptr, .has_arg = 0, .flag = nullptr, .val = 0},
  };
  // getopt writes no message, because each rank would write it
  opterr = 0;  // NOLINT(misc-include-cleaner)
  int opt = 0;
  // the colon at the start makes getopt_long give ':' for an option without its value
  // NOLINTNEXTLINE(concurrency-mt-unsafe,misc-include-cleaner)
  while ((opt = getopt_long(argc, argv, ":cht:w:", long_options.data(), nullptr)) != -1) {
    if (opt == 'h' || opt == version_option) {
      if (globals::my_rank == 0) {
        if (opt == 'h') {
          print_options_help(stdout, progname);
        } else {
          print_build_version();
        }
      }
      MPI_Finalize();
      std::exit(EXIT_SUCCESS);  // NOLINT(concurrency-mt-unsafe)
    }
    if (opt == 'c') {
      options.check_inputs_only = true;
    } else if (opt == 't') {
      char* parse_end = nullptr;
      const double spectrum_time_days = strtod(optarg, &parse_end);  // NOLINT(misc-include-cleaner)
      if (parse_end == optarg || *parse_end != '\0' || !std::isfinite(spectrum_time_days) || spectrum_time_days <= 0.) {
        stop_for_command_line_error(progname, std::format("invalid time in days '{}' given with -t option", optarg));
      }
      options.spectrum_times_days.push_back(spectrum_time_days);
    } else if (opt == 'w') {
      char* parse_end = nullptr;
      const double walltime_limit_hours = strtod(optarg, &parse_end);  // NOLINT(misc-include-cleaner)
      if (parse_end == optarg || *parse_end != '\0' || !std::isfinite(walltime_limit_hours) ||
          walltime_limit_hours <= 0.) {
        // silently accepting a bad value would disable the wall time limit instead of applying it
        stop_for_command_line_error(progname, std::format("invalid wall time hours '{}' given with -w option", optarg));
      }
      const double walltime_limit_seconds_exact = walltime_limit_hours * HOUR;
      if (!std::isfinite(walltime_limit_seconds_exact) || walltime_limit_seconds_exact < 1. ||
          walltime_limit_seconds_exact > std::numeric_limits<int>::max()) {
        stop_for_command_line_error(
            progname, std::format("wall time limit of {} hours is outside the range of 1 second to {} seconds", optarg,
                                  std::numeric_limits<int>::max()));
      }
      options.walltime_limit_seconds = static_cast<int>(std::round(walltime_limit_seconds_exact));
      options.walltime_limit_hours_str = optarg;
    } else if (opt == ':') {
      // NOLINTNEXTLINE(misc-include-cleaner)
      stop_for_command_line_error(progname, std::format("the option -{} needs a value", static_cast<char>(optopt)));
    } else {
      // arguments[optind - 1] holds an unknown long option, or a long option with a value that it does not take
      // NOLINTBEGIN(misc-include-cleaner)
      const std::string_view option_argument = arguments[static_cast<size_t>(optind - 1)];
      const std::string unknown_option = option_argument.starts_with("--")
                                             ? std::string{option_argument}
                                             : std::format("-{}", static_cast<char>(optopt));
      // NOLINTEND(misc-include-cleaner)
      stop_for_command_line_error(progname, std::format("unknown command line option '{}'", unknown_option));
    }
  }
  if (optind < argc) {
    stop_for_command_line_error(
        progname, std::format("unknown command line argument '{}'", arguments[static_cast<size_t>(optind)]));
  }
  if (!options.spectrum_times_days.empty() && !options.check_inputs_only) {
    stop_for_command_line_error(progname, "the option -t needs the option -c");
  }
  return options;
}

void open_log_files_and_log_job_configuration(const CommandLineOptions& options) {
#if defined(_OPENMP) && !defined(GPU_ON)
  // Explicitly turn off dynamic threads. The per-thread log file handles in mpi_logging.cc are threadprivate,
  // and OpenMP only guarantees that threadprivate data persists between parallel regions while the team size
  // stays fixed, which dynamic adjustment would break.
  omp_set_dynamic(0);
#pragma omp parallel
#endif
  {
    // initialise the thread and rank specific output file
    set_log_file(get_jobfolder_filepath(std::format("output_{}-{}.txt", globals::my_rank, get_thread_num())));

#ifdef _OPENMP
    printlnlog("OpenMP parallelisation is active with {} threads (max {})", omp_get_num_threads(), get_max_threads());
#else
    printlnlog("OpenMP parallelisation is not enabled in this build (this is normal)");
#endif
  }

#ifdef STDPAR_ON
  printlog("C++ standard parallelism (stdpar) is enabled");
#ifdef GPU_ON
  printlnlog(" with GPU support");
#else
  printlnlog(" with up to {} CPU threads", get_max_threads());
#endif
#endif

#ifdef GPU_ON
  printlnlog("GPU_ON is enabled");
#endif

  printlnlog("sn3d launched (this line marks the start time)");

  printlog("Integration method is: ");

#ifdef USE_SIMPSON_INTEGRATOR
  constexpr std::string_view integrator_quadrature = "Simpson rule with 2 * NPHIXSPOINTS + 1 equally spaced samples";
#else
  constexpr std::string_view integrator_quadrature = "Gauss-Kronrod quadrature";
#endif
  if constexpr (!RATECOEFF_INTEGRALS_USE_SIMPSON_RULE) {
    printlnlog("{}", integrator_quadrature);
  } else if constexpr (FREEBOUND_NU_ANALYTIC_EMISSIVITY_INTEGRAL) {
    printlnlog("Simpson rule with a sample at each table point for the rate coefficients");
  } else {
    printlnlog(
        "Simpson rule with a sample at each table point for the rate coefficients, {} to sample the frequency of a "
        "free-bound photon",
        integrator_quadrature);
  }

  if (!options.walltime_limit_hours_str.empty()) {
    printlnlog("command line argument specifies wall time hours '{}', so setting walltime_limit_seconds = {}",
               options.walltime_limit_hours_str, options.walltime_limit_seconds);
  }

  printlnlog("The per-rank output files go into the job folder '{}'", globals::jobfolder);

  log_git_metadata_and_artisoptions();

  printlnlog("sn3d compiled at {} on {}", __TIME__, __DATE__);

#if defined TESTMODE && TESTMODE
  printlnlog("TESTMODE is ON");
#endif

  printlnlog("process id (pid): {}", getpid());
  printlnlog("MPI enabled:");
  printlnlog("  rank {} of [0..{}] in MPI_COMM_WORLD", globals::my_rank, globals::nprocs - 1);
  printlnlog("  rank {} of [0..{}] in node {} of [0..{}]", globals::rank_in_node, globals::node_nprocs - 1,
             globals::node_id, globals::node_count - 1);
#ifdef MAX_NODE_SIZE
  printlnlog(
      "[warning] Compiled with MAX_NODE_SIZE {}, which may mean that there are more nodes reported than physically "
      "present",
      MAX_NODE_SIZE);
#endif
}

void read_input_and_initialise_simulation(std::span<Packet> packets) {
  // Read in parameters from input.txt
  read_parameterfile(packets);

  if (globals::simulation_continued_from_saved) {
    if (globals::nprocs_exspec != globals::nprocs) {
      fatal_crash("the restart files have {} ranks (nprocs_exspec in input.txt), but this simulation has {} ranks",
                  globals::nprocs_exspec, globals::nprocs);
    }
  } else {
    // sn3d writes one packet file for each rank
    globals::nprocs_exspec = globals::nprocs;
    if (globals::my_rank == 0) {
      update_parameterfile(-1);
    }
  }

  // Read in parameters from vpkt.txt
  if constexpr (VPKT_ON) {
    vpkt::read_vpktparameterfile();
  }

  read_atomicdata();

  chargetransfer::init();

  grid::read_ejecta_model();

  if (globals::my_rank == 0) {
    initialise_linelist_file();
  }

  printlnlog("timesteps {}", globals::ntimesteps);

  // Precalculate the rate coefficients for spontaneous and stimulated recombination
  // and for photoionisation. With the nebular approximation they only depend on T_e
  // T_R and W. W is easily factored out. For stimulated recombination we must assume
  // T_e = T_R for this precalculation.

  ratecoefficients_init();

  MPI_Barrier_allranks();

  setup_timesteps();

  if (globals::my_rank == 0) {
    write_timestep_file();
  }

  grid::init_grid();

  if (!globals::simulation_continued_from_saved) {
    packet_init(packets);
  }

  // log the range of model cells that setup_nstart_ndo() in grid.cc assigned to this rank for update_grid()
  const int nstart = grid::get_nstart(globals::my_rank);
  const int ndo = grid::get_ndo(globals::my_rank);
  const int ndo_nonempty = grid::get_ndo_nonempty(globals::my_rank);
  if (ndo > 0) {
    printlnlog(
        "process rank {} (of 0..{}) assigned {} modelgrid cells ({} nonempty): cells [{}..{}] (model "
        "has max mgi {})",
        globals::my_rank, globals::nprocs - 1, ndo, ndo_nonempty, nstart, nstart + ndo - 1, grid::get_npts_model() - 1);
  } else {
    printlnlog("process rank {} (of 0..{}) assigned {} modelgrid cells ({} nonempty)", globals::my_rank,
               globals::nprocs - 1, ndo, ndo_nonempty);
  }

  MPI_Barrier_allranks();
  globals::timestep = globals::timestep_initial;

  macroatom_open_file();
  estimators_file.open("estimators", ndo > 0, "");
  if (globals::total_nlte_levels > 0) {
    nltepop_open_file();
  }

  // initialise or read in virtual packet spectra
  vpkt::init(globals::timestep, globals::simulation_continued_from_saved);

  setup_cellcache();
}

void log_job_end(const bool terminate_early) {
  // The main calculation is now over. The packets now have all stored the time, place and direction
  // at which they left the grid. Also their rest frame energies and frequencies.
  // sn3d has written the spectra and light curves. exspec can make them again from the packet files.

  MPI_Barrier_allranks();

  if (terminate_early) {
    printlnlog("RESTART_NEEDED to continue model");
  } else if (globals::ntimesteps > globals::timestep_finish) {
    // the requested range is complete, and a restart with an unchanged input.txt cannot progress
    // (update_parameterfile() never advances timestep_finish). Do not print RESTART_NEEDED, which the
    // cluster job scripts detect to resubmit a continuation job
    printlnlog(
        "Completed the requested timestep range, but the model has only run {} of {} timesteps. To continue the "
        "model, increase timestep_finish in input.txt and resubmit",
        globals::timestep_finish, globals::ntimesteps);
  } else {
    printlnlog("No need for restart");
  }

  const auto warning_message_count = get_warning_message_count_of_all_ranks();
  printlnlog("The logs of all ranks have {} warnings from this job.", warning_message_count);

  MPI_Barrier_allranks();
  const auto real_time_end = std::chrono::steady_clock::now();
  const auto wallclock_hours = std::chrono::duration<double>(real_time_end - real_time_start).count() / HOUR;
  printlnlog(
      "sn3d finished (job: pktprop ts {} to ts {} grid-preprop, {:.3f} wallclock hours * {} processes * {} "
      "threads = {:.3f} core hours)",
      globals::timestep_initial, globals::timestep - 1, wallclock_hours, globals::nprocs, get_max_threads(),
      wallclock_hours * globals::nprocs * get_max_threads());
}

}  // anonymous namespace

auto main(int argc, char* argv[]) -> int {
  real_time_start = std::chrono::steady_clock::now();

  initialise_mpi(argc, argv);
  set_terminate_handler_to_fatal_error();

  globals::setup_mpi_vars();

  const auto options = parse_command_line(argc, argv);

  if (options.check_inputs_only) {
    enter_inputcheck_folder();
  }

  check_already_running();

  setup_jobfolder();

  if (globals::my_rank == 0) {
    // the standard output goes to the log of the Slurm job, which then names the job folder
    std::println("job folder: {}", globals::jobfolder);
    std::fflush(stdout);
  }

  open_log_files_and_log_job_configuration(options);

  if (NUM_PACKETS < globals::nprocs) {
    fatal_crash("NUM_PACKETS = {} is less than the {} ranks, but every rank needs a packet", NUM_PACKETS,
                globals::nprocs);
  }
  // the ranks share NUM_PACKETS equally, and the first ranks get one packet each of the remainder
  const auto [firstpktindex_thisrank, npkts_thisrank] = get_range_chunk(NUM_PACKETS, globals::nprocs, globals::my_rank);
  // packet_init() and Packet::number hold the packet index of a rank in an int
  assert_always(npkts_thisrank <= std::numeric_limits<int>::max());

  printlnlog("Simulation propagates {} packets on this rank (total {:g} with nprocs {})", npkts_thisrank,
             static_cast<double>(NUM_PACKETS), globals::nprocs);

  printlnlog("[info] mem_usage: packets occupy {:.3f} MB", npkts_thisrank * sizeof(Packet) / 1024. / 1024.);

  std::vector<Packet> packets;
  // an input check of a new simulation places one pellet, so that a low rank count needs little memory
  reserve_resize(packets, options.check_inputs_only ? 1 : npkts_thisrank);

  read_input_and_initialise_simulation(packets);

  if (options.check_inputs_only) {
    if (globals::simulation_continued_from_saved) {
      reserve_resize(packets, npkts_thisrank);
      read_packet_restart_file(globals::timestep, packets);
    } else {
      printlnlog("The input check placed only one pellet for each rank.");
    }
    MPI_Barrier_allranks();
    printlnlog("The input check is complete. sn3d stops before timestep {}.", globals::timestep);
    rusage resource_usage{};  // NOLINT(misc-include-cleaner)
    getrusage(RUSAGE_SELF, &resource_usage);
    // macOS gives ru_maxrss in bytes, and Linux gives it in kilobytes
#ifdef __APPLE__
    auto peak_resident_memory_MB = resource_usage.ru_maxrss / 1024. / 1024.;
#else
    // NOLINTNEXTLINE(cppcoreguidelines-pro-type-union-access): glibc declares ru_maxrss in an anonymous union
    auto peak_resident_memory_MB = resource_usage.ru_maxrss / 1024.;
#endif
    MPI_Allreduce_safe(peak_resident_memory_MB, MPI_MAX, MPI_COMM_WORLD);
    if (globals::my_rank == 0) {
      std::println(
          "input check: {} of the {} model cells have matter and a propagation cell. compositiondata.txt has {} "
          "elements, and their atomic data has {} ions, {} levels ({} excited NLTE levels and superlevels), and {} "
          "lines.",
          grid::get_nonempty_npts_model(), grid::get_npts_model(), get_nelements(), get_includedions(),
          get_includedlevels(), globals::total_nlte_levels, globals::nlines);
      for (const auto& sentence : grid::sentences_on_elements_without_atomic_data) {
        std::println("input check: {}", sentence);
      }
      print_arrival_time_range(options.spectrum_times_days);
      if (globals::simulation_continued_from_saved) {
        std::println(
            "input check: the largest peak memory of one rank is {:.0f} MB, with the packets of the restart files.",
            peak_resident_memory_MB);
      } else {
        std::println(
            "input check: the largest peak memory of one rank is {:.0f} MB. A rank needs {} bytes more for each of "
            "its packets.",
            peak_resident_memory_MB, sizeof(Packet));
      }
      std::println("input check: complete");
    }
    MPI_Finalize();
    std::filesystem::remove("artis.pid");
    return 0;
  }

  bool terminate_early = false;
  while (globals::timestep < globals::timestep_finish && !terminate_early) {
    MPI_Barrier_allranks();

    const auto timestep_start_time = std::chrono::steady_clock::now();
    terminate_early = do_timestep(globals::timestep, packets, options.walltime_limit_seconds);

    if (!terminate_early) {
      const int requested_timesteps_remaining = globals::timestep_finish - globals::timestep - 1;
      const double timestep_hours =
          std::chrono::duration<double>(std::chrono::steady_clock::now() - timestep_start_time).count() / HOUR;
      const auto warning_message_count = get_warning_message_count_of_all_ranks();
      printlnlog(
          "timestep {} is complete ({} of {} timesteps of the model) after {:.2f} hours. If each timestep takes this "
          "time, the remaining {} requested timesteps take {:.2f} hours. The logs of all ranks have {} warnings from "
          "this job.",
          globals::timestep, globals::timestep + 1, globals::ntimesteps, timestep_hours, requested_timesteps_remaining,
          timestep_hours * requested_timesteps_remaining, warning_message_count);
    }

    globals::timestep++;
  }

  log_job_end(terminate_early);

  MPI_Finalize();

  std::filesystem::remove("artis.pid");

  return 0;
}
