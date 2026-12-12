// The numerical integrators of the rate coefficient integrals: adaptive Gauss-Kronrod quadrature, and a composite
// Simpson rule. A build with USE_SIMPSON_INTEGRATOR, e.g. a GPU build, has only the Simpson rule.

#ifndef INTEGRATOR_H
#define INTEGRATOR_H

#include <algorithm>
#include <cmath>

#include "artisoptions.h"
#include "atomic.h"
#include "globals.h"
#include "mpi_logging.h"

#ifndef USE_SIMPSON_INTEGRATOR
#include "gausskronrod.h"
#endif

template <class F>
constexpr auto simpson_integrator(const F& func_integrand, const double a, const double b, const int samplecount)
    -> double {
  assert_testmodeonly(samplecount % 2 == 1);

  const double deltax = (b - a) / (samplecount - 1);

  double integral = 0.;
  for (int i = 0; i < samplecount; i++) {
    // composite Simpson rule with an odd sample count n:
    // integral = deltax / 3 * (f(x_0) + 4 f(x_1) + 2 f(x_2) + ... + 4 f(x_{n-2}) + f(x_{n-1}))
    // The weights are 1, 4, 2, ..., 2, 4, 1. The division by 3 comes after the loop.
    double weight{1.};
    if (i > 0 && i < (samplecount - 1)) {
      weight = (i % 2 == 0) ? 2. : 4.;
    }

    const double x = a + (deltax * i);

    integral += weight * func_integrand(x) * deltax;
  }
  integral /= 3.;

  return integral;
}

template <int GKNPOINTS = 61, class F>
auto integrator(const F& func_integrand, const double a, const double b, [[maybe_unused]] const double epsrel,
                double* abserr) -> double {
#ifdef USE_SIMPSON_INTEGRATOR
  // need an odd number for Simpson rule
  const int samplecount = std::max(3, (globals::NPHIXSPOINTS * 2) + 1);

  *abserr = 0.;
  return simpson_integrator(func_integrand, a, b, samplecount);

#else

  // adaptive Gauss-Kronrod integrator (bit-identical extraction of Boost.Math's gauss_kronrod::integrate)
  return gauss_kronrod_integrate<GKNPOINTS>(func_integrand, a, b, 15, epsrel, abserr);

#endif
}

// Integrate a rate coefficient integrand over the frequency range of a photoionisation cross-section table (see
// RATECOEFF_INTEGRALS_USE_SIMPSON_RULE).
template <class F>
auto ratecoeff_integrator(const F& func_integrand, const double a, const double b, [[maybe_unused]] const double epsrel,
                          double* abserr) -> double {
  if constexpr (RATECOEFF_INTEGRALS_USE_SIMPSON_RULE) {
    // a sample at each table point and at the middle of each table interval
    // nearest integer, because nvc++ has no std::lround for a device
    const int table_interval_count =
        static_cast<int>(std::floor(((last_phixs_nuovernuedge - 1.) / globals::NPHIXSNUINCREMENT) + 0.5));
    *abserr = 0.;
    return simpson_integrator(func_integrand, a, b, std::max(3, (2 * table_interval_count) + 1));
  } else {
    return integrator(func_integrand, a, b, epsrel, abserr);
  }
}

#endif  // INTEGRATOR_H
