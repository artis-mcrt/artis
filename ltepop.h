// Declarations for LTE/approximate-NLTE level populations and ionisation balance (ltepop.cc).

#ifndef LTEPOP_H
#define LTEPOP_H

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>
#include <vector>

#include "artisoptions.h"
#include "atomic.h"
#include "constants.h"
#include "globals.h"
#include "grid.h"
#include "mpi_logging.h"

// A warning condition can persist across the many evaluations that the nne solver and the T_e finder make for one
// cell. is_first_occurrence() returns true only at the first call for a cell and timestep, so the caller writes the
// warning one time. Test the marker in the function that writes the warning. Then the warning also comes when a
// different solver calls that function.
struct CellWarningMarker {
  ptrdiff_t nonemptymgi{-1};
  int timestep{-1};

  // returns true the first time it is called for a particular cell and timestep
  auto is_first_occurrence(const ptrdiff_t nonemptymgi_in) -> bool {
    if (nonemptymgi_in == nonemptymgi && globals::timestep == timestep) {
      return false;
    }
    nonemptymgi = nonemptymgi_in;
    timestep = globals::timestep;
    return true;
  }
};

// Floor of nne. The stored nne is a float, and a fast-math build flushes a denormal float to zero.
constexpr double MINNNE = std::max(MINPOP, static_cast<double>(std::numeric_limits<float>::min()));

// Level population [cm^-3]: NLTE where the solver provided one, else Boltzmann off the ground level. Floored at
// MINPOP when the element is present (0 when it is absent), except where the underlying calculation flags that
// the floor should be skipped, which it does for populations that came from the NLTE solver.
[[gnu::pure]] [[nodiscard]] DEVICE_FUNC auto calculate_levelpop(int nonemptymgi, int element, int ion, int level)
    -> double;

// Level population [cm^-3] forced to LTE, ignoring any NLTE solution. Unlike calculate_levelpop(), no MINPOP
// floor is applied to excited levels, so this can return an arbitrarily small population.
[[gnu::pure]] [[nodiscard]] auto calculate_levelpop_boltzmann(int nonemptymgi, int element, int ion, int level)
    -> double;

// Return the highest ion stage that this cell must include, as an ion index, or -1 if the element has no ions.
// The populations of the higher ion stages are zero. The function truncates the list of ions at two points:
// 1. At the first ion that the radiation field cannot reach: the ionisation rate estimator of the ion is zero.
//    This truncation does not apply if the cell uses the Saha ion balance. It also does not apply if non-thermal
//    ionisation is on and the cell has a non-thermal deposition, because this deposition can populate the higher
//    ions.
// 2. At the ion where the cumulative product of nne_hi * phi becomes infinite. nne_hi is an assumed maximum
//    electron density.
// With force_saha, the function uses the Saha ion balance also for an element with NLTE levels. Without it, the
// function returns all ions of such an element with no truncation. Set force_saha when the populations that follow
// are also LTE.
[[nodiscard]] auto find_uppermost_ion(int nonemptymgi, int element, double nne_hi, bool force_saha) -> int;

// Solve for the free electron density self-consistently (the ion balance depends on nne, which is itself the
// sum of the ionic charges) and store nne and the ion populations in the grid.
void calculate_ion_balance_nne(int nonemptymgi);

void calculate_cellpartfuncts(int nonemptymgi, int element);

// Calculate the ion fractions with the sums of the logarithms of the population ratios, so that no product overflows.
// Element i of pop_ratios_ion_to_upperion is the population of ion i divided by the population of ion i + 1.
void calculate_ionfractions_from_pop_ratios(std::span<const double> pop_ratios_ion_to_upperion,
                                            std::span<double> ionfractions);

// The ion fractions, indexed by ion index. use_phi_saha selects the Saha balance rather than the
// photoionisation/recombination balance. Use the size of the vector as the upper bound, not the uppermost_ion of
// the cell. The result is empty when uppermost_ion is negative. The caller gives the buffer, so a loop over many
// evaluations does no heap allocation. The function resizes it.
//
// The function multiplies nne and the phi factors from the uppermost ion down, and it adds the products. If the sum
// is not finite, the function calculates the fractions with calculate_ionfractions_from_pop_ratios(). With
// zero_fractions_after_overflow, it gives zero fractions instead. In each other case, the fractions sum to one.
void calculate_ionfractions(int element, int nonemptymgi, double nne, bool use_phi_saha,
                            std::vector<double>& ionfractions, bool zero_fractions_after_overflow = false);

// Set ground level populations from Saha LTE or photoionisation equilibrium. Writes every ion of the element
// unconditionally, so callers must themselves skip elements whose populations the NLTE solver owns (or call it
// deliberately to overwrite them). force_saha only selects the Saha phi factors here; unlike in
// find_uppermost_ion() it does not also gate on whether the element has NLTE levels. Works up to the cell's
// stored uppermost_ion, so that must already be consistent with the balance chosen here.
void set_groundlevelpops(int nonemptymgi, int element, float nne, bool force_saha);

// Level population [cm^-3] read from the cell cache rather than recomputed: the fast path for packet
// propagation. Requires the cache to already hold this cell.
[[gnu::pure]] [[nodiscard]] inline DEVICE_FUNC auto get_cellcache_levelpop(const int nonemptymgi,
                                                                           const int uniquelevelindex) -> double {
  assert_testmodeonly(get_cellcache(nonemptymgi).nonemptymgi == nonemptymgi);

  const auto nn = get_cellcache(nonemptymgi).alllevels_pops[uniquelevelindex];
  assert_testmodeonly(nn >= 0.);
  return nn;
}

// as above, by (element, ion, level)
[[gnu::pure]] [[nodiscard]] inline DEVICE_FUNC auto get_cellcache_levelpop(const int nonemptymgi, const int element,
                                                                           const int ion, const int level) -> double {
  return get_cellcache_levelpop(nonemptymgi, get_uniquelevelindex(element, ion, level));
}

// Return the ground level population of an ion in the cell nonemptymgi, which the grid update stored.
[[gnu::pure]] [[nodiscard]] inline DEVICE_FUNC auto get_groundlevelpop(const int nonemptymgi, const int element,
                                                                       const int ion) -> double {
  testmodeassert_valid_ion(element, ion);

  const double nn = grid::ion_groundlevelpops_allcells[get_cellionindex(nonemptymgi, element, ion)];
  if (nn < MINPOP) {
    if (grid::get_elem_massfrac(nonemptymgi, element) > 0) {
      return MINPOP;
    }
    return 0.;
  }
  return nn;
}

// Store an ion's ground level population for a cell (usually calculated during update_grid).
inline void set_groundlevelpop(const ptrdiff_t nonemptymgi, const int element, const int ion,
                               const float groundlevelpop) {
  grid::ion_groundlevelpops_allcells[get_cellionindex(nonemptymgi, element, ion)] = groundlevelpop;
}

// Return an ion's partition function for a cell, which was precalculated during update_grid.
[[gnu::pure]] [[nodiscard]] inline auto get_ion_partfunct(const ptrdiff_t nonemptymgi, const int element, const int ion)
    -> float {
  return grid::ion_partfuncts_allcells[get_cellionindex(nonemptymgi, element, ion)];
}

// Store an ion's partition function for a cell.
inline void set_ion_partfunct(const int nonemptymgi, const int element, const int ion, const float partfunct) {
  grid::ion_partfuncts_allcells[get_cellionindex(nonemptymgi, element, ion)] = partfunct;
}

// Use the ground level population and partition function to get an ion population
[[gnu::pure]] [[nodiscard]] inline auto get_nnion(const int nonemptymgi, const int element, const int ion) -> double {
  const auto nnion = get_groundlevelpop(nonemptymgi, element, ion) * get_ion_partfunct(nonemptymgi, element, ion) /
                     stat_weight(element, ion, 0);
  assert_testmodeonly(nnion >= 0.);
  assert_testmodeonly(std::isfinite(nnion));
  return nnion;
}

#endif  // LTEPOP_H
