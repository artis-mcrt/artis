// Declarations for the radiation field model (radfield.cc).

#ifndef RADFIELD_H
#define RADFIELD_H

#include <cmath>
#include <cstddef>
#include <cstdio>
#include <optional>

#include "constants.h"
#include "rpkt.h"

namespace radfield {

void zero_estimators();
void add_packet_group_bfrates_to_node_shared_accumulators(ptrdiff_t cellcache_groupid);
void init();
DEVICE_FUNC void update_estimators(ptrdiff_t nonemptymgi, double distance_e_cmf, double nu_cmf,
                                   const Phixslist& phixslist, bool thickcell);
DEVICE_FUNC void update_lineestimator(int nonemptymgi, int lineindex, double increment);
[[gnu::pure]] [[nodiscard]] DEVICE_FUNC auto radfield(double nu, int nonemptymgi) -> double;
// Fit the radiation field of one cell: the full-spectrum dilute blackbody (W, T_R), and with
// MULTIBIN_RADFIELD_FIRST_TIMESTEP one (W, T_R) per bin. T_R of a bin comes from the ratio nuJ/J, then W from J. The
// top superbin uses T_e. Shingles et al. (2020), MNRAS, 492, 2029-2043, Section 2.2.2, doi:10.1093/mnras/stz3412.
void fit_parameters(int nonemptymgi, int timestep);
void write_timestep_text();
void set_J_normfactor(int nonemptymgi, double normfactor);
void invalidate_bin_fits(int nonemptymgi);
void normalise_J(int nonemptymgi, double estimator_normfactor_over4pi);
void normalise_nuJ(int nonemptymgi, double estimator_normfactor_over4pi);
[[nodiscard]] auto get_T_J_from_J(int nonemptymgi) -> float;
[[nodiscard]] auto get_Jblueindex(int lineindex) -> int;
// The detailed line estimator of the last timestep, or no value for a cell that was thick and collected none
[[nodiscard]] auto get_Jb_lu(int nonemptymgi, int jblueindex) -> std::optional<double>;
void reduce_estimators();
void do_MPI_Bcast(ptrdiff_t nstart_nonempty, ptrdiff_t ndo_nonempty, int root, int root_node_id);
void write_restart_data(FILE* gridsave_file);
void read_restart_data(FILE* gridsave_file);
void normalise_bf_estimators(int nts, int nts_prev, double deltat);
[[nodiscard]] DEVICE_FUNC auto get_bfrate_estimator(int element, int lowerion, int lower, int phixstargetindex,
                                                    int nonemptymgi) -> double;

// Compute the integral of the Planck function (or nu times the Planck function) between frequency nu=nu_low to
// nu=nu_high. Units are ergs/s/sr/cm2 for the integral of the Planck function, and ergs/s2/sr/cm2 for the integral of
// nu times the Planck function.
[[nodiscard]] auto calculate_planck_integral(double temperature, double nu_low, double nu_high, bool times_nu)
    -> double;

// get Planck function spectral radiance B_nu [ergs/s/sr/cm2/Hz] for a black body for some temperature [K]
[[gnu::const]] [[nodiscard]] constexpr auto planck(const double nu, const double temperature) -> double {
  return 2 * H * pow3(nu) / pow2(CLIGHT) / std::expm1(HOVERKB * nu / temperature);
}

}  // namespace radfield

#endif  // RADFIELD_H
