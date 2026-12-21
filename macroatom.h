// Declarations for the macro-atom machinery (macroatom.cc).

#ifndef MACROATOM_H
#define MACROATOM_H

#include <cmath>

#include "constants.h"
#include "packet.h"

void macroatom_open_file();
void macroatom_write_timestep_text();

// Follow an activated macro-atom through stochastic internal energy-flow transitions until it deactivates as an
// r-packet or k-packet. Actions are selected in proportion to the local radiative, collisional, and non-thermal rates.
// Lucy (2002), A&A, 384, 725-735, doi:10.1051/0004-6361:20011756; Lucy (2003), A&A, 403, 261-275,
// doi:10.1051/0004-6361:20030357.
DEVICE_FUNC void do_macroatom(Packet& pkt, const MacroAtomState& pktmastate);

// prepopulate the macro-atom transition rates of one level into the cellcache. cellcacheslot_populate() calls
// this in multi-slot mode (GPU_ON), where the slot is shared between the ranks of a node and no lazy fill under a
// mutex is possible.
DEVICE_FUNC void calculate_cellcache_macroatom_transitionrates(int nonemptymgi, int uniquelevelindex, double t_mid);

// Approximate radiative and collisional rates, following Kromer & Sim (2009), MNRAS, 398, 1809-1826,
// doi:10.1111/j.1365-2966.2009.15256.x, Sections 3.5.1-3.5.2. The clumpednne argument is normally the free
// electron density of the cell times its clumping factor. The startup calibration of the recombination rates in
// ratecoeff.cc gives 1, so that the factor cancels out of the coefficient that it calculates.

// Radiative excitation rate coefficient. Multiply it by the population of the lower level to get a rate [s^-1].
// sobolev_time is the time t multiplied by grid::get_inverse_lorentz_factor().
[[gnu::pure]] [[nodiscard]] auto rad_excitation_ratecoeff(int nonemptymgi, double upper_statweight, double einstein_A,
                                                          double epsilon_trans, double nnlevel_lower,
                                                          double nnlevel_upper, double statweight_lower,
                                                          int alltransindex, double sobolev_time) -> double;

// Radiative recombination rate from the upper-ion level given by the lower level's phixstargetindex-th
// photoionisation target. Multiply by the upper-level population to obtain a rate per second.
[[gnu::pure]] [[nodiscard]] auto rad_recombination_ratecoeff(float T_e, float clumpednne, int element, int upperion,
                                                             int lowerionlevel, int phixstargetindex) -> double;

// Collisional (three-body) recombination rate from the upper-ion level given by the lower level's
// phixstargetindex-th photoionisation target; the detailed-balance reverse of col_ionisation_ratecoeff().
// Multiply by the upper-level population to obtain a rate per second.
[[gnu::pure]] [[nodiscard]] auto col_recombination_ratecoeff(float T_e, float clumpednne, int element, int upperion,
                                                             int lower, int phixstargetindex, double epsilon_trans)
    -> double;

// Collisional ionisation rate. Multiply by the lower-level population to obtain a rate per second.
[[gnu::pure]] [[nodiscard]] auto col_ionisation_ratecoeff(float T_e, float clumpednne, int element, int ion, int lower,
                                                          int phixstargetindex, double epsilon_trans) -> double;

// Collisional de-excitation rate. Multiply by the upper-level population to obtain a rate per second.
[[gnu::pure]] [[nodiscard]] auto col_deexcitation_ratecoeff(float T_e, float clumpednne, double epsilon_trans,
                                                            double upperstatweight, double lowerstatweight,
                                                            int alltransindex) -> double;

// Collisional excitation rate. Multiply by the lower-level population to obtain a rate per second.
// (same parameter order as col_deexcitation_ratecoeff)
[[gnu::pure]] [[nodiscard]] auto col_excitation_ratecoeff(float T_e, float clumpednne, double epsilon_trans,
                                                          double upperstatweight, double lowerstatweight,
                                                          int alltransindex) -> double;

// Sobolev-escape radiative deexcitation rate; multiply by the upper-level population to obtain a rate per second.
// sobolev_time is the time t multiplied by grid::get_inverse_lorentz_factor().
// Kromer & Sim (2009), MNRAS, 398, 1809-1826, doi:10.1111/j.1365-2966.2009.15256.x, Section 3.5.2.
[[gnu::const]] [[nodiscard]] constexpr auto rad_deexcitation_ratecoeff(
    const double epsilon_trans, const float A_ul, const double upperstatweight, const double lowerstatweight,
    const double nnlevelupper, const double nnlevellower, const double sobolev_time) -> double {
  const double nu_trans = epsilon_trans / H;

  const double B_ul = CLIGHTSQUAREDOVERTWOH / pow3(nu_trans) * A_ul;
  const double B_lu = upperstatweight / lowerstatweight * B_ul;

  const double tau_sobolev = ((B_lu * nnlevellower) - (B_ul * nnlevelupper)) * HCLIGHTOVERFOURPI * sobolev_time;

  if (tau_sobolev > 1e-100) {
    const double beta = 1.0 / tau_sobolev * (-std::expm1(-tau_sobolev));
    const auto R = A_ul * beta;
    return R;
  }
  // tau_sobolev ~ zero (optically thin, escape probability beta -> 1) or negative (inverted level
  // populations, where the Sobolev beta would exceed one and is clamped to the thin-limit value here,
  // consistent with the r-packet line walk, which clamps tau at zero so that r-packets see a transparent line)
  return A_ul;
}

#endif  // MACROATOM_H
