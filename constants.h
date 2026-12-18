// Physical constants (CGS units), unit conversions, and low-level helpers (atomicadd,
// cache-line alignment) used throughout the code.

#ifndef CONSTANTS_H
#define CONSTANTS_H

#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <new>
#include <numbers>
#include <string_view>
#include <utility>
#include <version>

[[gnu::const]] constexpr auto pow2(auto x) { return x * x; }
[[gnu::const]] constexpr auto pow3(auto x) { return x * x * x; }
[[gnu::const]] constexpr auto pow4(auto x) { return pow2(x) * pow2(x); }
[[gnu::const]] constexpr auto pow5(auto x) { return pow4(x) * x; }

// fundamental constants

constexpr double CLIGHT = 2.99792458e+10;  // Speed of light [cm/s]
constexpr double CLIGHT_PROP = CLIGHT;  // Speed of light for ray travel. Physically = CLIGHT but
                                        // can be changed for testing.
constexpr double H = 6.6260755e-27;  // Planck constant [erg s]
constexpr double MSUN = 1.98855e+33;  // Solar mass [g]
constexpr double LSUN = 3.826e+33;  // Solar luminosity [erg/s]
constexpr double MH = 1.67352e-24;  // Mass of hydrogen atom [g]
// Atomic mass unit, 1/12 of the mass of a C12 atom [g]. The value is from Mohr, Newell, Taylor & Tiesinga (2025),
// Rev. Mod. Phys., 97, 025002, doi:10.1103/RevModPhys.97.025002 (CODATA 2022).
constexpr double AMU = 1.66053906892e-24;
constexpr double ME = 9.1093897e-28;  // Mass of free electron [g]
constexpr double MALPHA = 6.6446573357e-24;  // Mass of an alpha particle [g]
constexpr double QE = 4.80325E-10;  // elementary charge in cgs units [statcoulomb]
constexpr double PI = std::numbers::pi;
constexpr double EV = 1.6021772e-12;  // eV to ergs [erg/eV]
constexpr double MEV = 1.6021772e-6;  // MeV to ergs [erg/MeV]
constexpr double DAY = 86400.;  // day to seconds [s/day]
constexpr double HOUR = 3600.;  // hour to seconds [s/hour]
constexpr double SIGMA_T = 6.6524e-25;  // Thomson cross-section [cm2]
constexpr double THOMSON_LIMIT = 1e-2;  // Limit below which e-scattering is Thomson
constexpr double PARSEC = 3.0857e+18;  // pc to cm [cm/pc]
constexpr double KB = 1.38064852e-16;  // Boltzmann constant [erg/K]
constexpr double STEBO = 5.670400e-5;  // Stefan-Boltzmann constant [erg cm^-2 s^-1 K^-4.]
                                       // (data from NIST http://physics.nist.gov/cgi-bin/cuu/Value?eqsigma)
constexpr double SAHACONST = 2.0706659e-16;  // Saha constant

constexpr double EULERGAMMA = std::numbers::egamma;

// exp(EULERGAMMA) = 1.781072... This is the gamma of the Coulomb logarithm ln[m v^3 / (gamma e^2 omega_p)]
// in eq. 4 of Schunk & Hays (1971), Planet. Space Sci., 19, 113-117, doi:10.1016/0032-0633(71)90071-7, and
// eq. 2 of Kozma & Fransson (1992), ApJ, 390, 602-621, doi:10.1086/171311. Schunk & Hays (p. 114) define it
// by "ln gamma is Euler's constant", i.e. gamma = exp(EULERGAMMA), not EULERGAMMA itself.
// Not calculated with std::exp() because that is not constexpr in libc++.
constexpr double EXP_EULERGAMMA = 1.7810724179901979852;

// numerical constants

constexpr double CLIGHTSQUARED = pow2(CLIGHT);  // Speed of light squared [cm^2/s^2]
constexpr double CLIGHTSQUAREDOVERTWOH = pow2(CLIGHT) / (2 * H);

constexpr double HOVERKB = H / KB;
constexpr double FOURPI = 4 * PI;
constexpr double HCLIGHTOVERFOURPI = H * CLIGHT / (4 * PI);

constexpr double H_ionpot = 13.5979996 * EV;

// The constant A of the Lotz formula sigma = A q ln(E/I) / (E I) for the electron-impact ionisation cross section of
// one shell with q electrons and the binding energy I. All of the ARTIS code uses this one value of A.
//
// The value is that of Axelrod (1980), PhD thesis, University of California, Santa Cruz. He normalised
// A = 1.33e-14 [cm^2 eV^2] at 10 keV to the mean of two cross section tabulations. The energies near the threshold set
// the heating and ionisation fractions, and there this value is low.
//
// Lotz (1967), Z. Phys., 206, 205-211, doi:10.1007/BF01325928, gives A = 4.5e-14 [cm^2 eV^2] for the form with one
// parameter. Lotz uses this form for highly charged ions. For a neutral atom or an ion of low charge, Lotz uses the
// extended form with three parameters for each shell i:
//   sigma = sum_i a_i q_i ln(E/I_i) / (E I_i) {1 - b_i exp[-c_i (E/I_i - 1)]}.
// Lotz (1968), Z. Phys., 216, 241-247, doi:10.1007/BF01392963, gives a_i, b_i, and c_i for H to Ca, and Lotz (1969),
// Z. Phys., 220, 466-472, doi:10.1007/BF01394789, gives them for Sc to Zn. A later change can use 4.5e-14 for the
// highly charged ions and the extended form for the other ions.
constexpr double LOTZ_FORMULA_CONSTANT_A = 1.33e-14 * EV * EV;  // [cm^2 erg^2]

// atomic units
constexpr double A_BOHR_CM = 5.29177211e-9;  // Bohr radius [cm]
constexpr double E_HARTREE = 4.35974472e-11;  // Hartree energy [erg]
constexpr double V_ATOMIC_CMS = 2.18769126e8;  // atomic unit of velocity [cm/s]

enum class GridType {
  SPHERICAL1D,  // 1D radial shells (non-uniform dr)
  CYLINDRICAL2D,  // 2D cylindrical grid with uniform dz, drcyl
  CARTESIAN3D,  // 3D Cartesian cubic grid with uniform dx=dy=dz
  // 2D spherical grid of the radius r and the polar angle theta from the +z axis, with rotational symmetry around
  // the z axis. model.txt gives the edges of the cells on each axis, thus the cell widths can be different.
  SPHERICAL2D,
  // 3D spherical grid of r, theta, and the azimuthal angle phi = atan2(y, x). model.txt gives the cell edges.
  SPHERICAL3D,
};

// constant for van-Regemorter approximation.
constexpr double C_0 = 5.465e-11;

enum class TimeStepSizeMethod { LOGARITHMIC, CONSTANT, LOGARITHMIC_THEN_CONSTANT, CONSTANT_THEN_LOGARITHMIC };

enum class GammaThermalisationScheme { FREQUENCYDEPENDENT, BARNES, WOLLAEGER, GUTTMAN };
enum class ParticleThermalisationScheme {
  INSTANTFULLDEPOSITION,
  TIMEDEPENDENT,
  TIMEDEPENDENT_WITH_ADIABATIC_LOSS,
  TIMEDEPENDENT_WITH_ADIABATIC_LOSS_ULTRARELATIVISTICLIMIT,
  TIMEDEPENDENTWITHGAMMAPRODUCTS,
  BARNES,
  WOLLAEGER,
};

enum class RpktGreyType { FEGROUP_APPROX, TANAKA2020_ELECTRONFRAC, JUST2022_TEMP_LANTHANIDEFRAC };

enum class BinnedOpacityLineWeight { EXPANSION, LINEBINNEDCAPPED, LINEBINNED };

// how the code handles the energy that the non-thermal leptons deposit
// NT_OFF: no non-thermal ionisation
// NT_SPENCERFANO: the detailed Spencer-Fano solution, which also gives the non-thermal excitation rates
// NT_AXELRODAPPROX: the work function approximation of Axelrod (1980), PhD thesis, University of California,
// Santa Cruz, with fixed energy fractions
enum class NonThermalScheme { NT_OFF, NT_SPENCERFANO, NT_AXELRODAPPROX };

using Vec3d = std::array<double, 3>;

constexpr std::string_view outdir_resfiles{"speclc_angle_res/"};

constexpr std::array datafolders{"./", "data/", "artis/data/"};

#ifndef TESTMODE
#define TESTMODE false
#endif

#ifdef GPU_ON
constexpr bool cellcache_singleslot = false;
#else
constexpr bool cellcache_singleslot = true;
#endif

#ifdef __HIPCC__
#define THREADLOCALONHOST
#else
#define THREADLOCALONHOST thread_local
#endif

#ifdef __NVCOMPILER
// nvc++ : single-pass. Each macro becomes an independent "if target".
#include <nv/target>
#define MY_IF_DEVICE(...) NV_IF_TARGET(NV_IS_DEVICE, (__VA_ARGS__))
#define MY_IF_HOST(...) NV_IF_TARGET(NV_IS_HOST, (__VA_ARGS__))
#elif (defined(__HIP_DEVICE_COMPILE__) && __HIP_DEVICE_COMPILE__) || defined(__CUDA_ARCH__)
// Device pass of a multi-pass compiler (HIP-Clang / nvcc).
#define MY_IF_DEVICE(...) __VA_ARGS__
#define MY_IF_HOST(...)
#else
// Host pass of HIP/nvcc, OR a plain CPU-only compiler (gcc/clang/icc).
#define MY_IF_DEVICE(...)
#define MY_IF_HOST(...) __VA_ARGS__
#endif

#if defined(__device__) && defined(GPU_ON)
#define DEVICE_FUNC __host__ __device__
#else
#define DEVICE_FUNC
#endif

#if defined REPRODUCIBLE && REPRODUCIBLE
#define SORT_OR_STABLE_SORT stable_sort
#else
#define SORT_OR_STABLE_SORT sort
#endif

#ifdef STDPAR_ON
#include <execution>

#ifdef __HIPCC__
#define EXEC_PAR_UNSEQ std::execution::par,
#else
#define EXEC_PAR_UNSEQ std::execution::par_unseq,
#endif
#define EXEC_PAR std::execution::par,
#else
#define EXEC_PAR_UNSEQ
#define EXEC_PAR
#endif

// Index of the lowest set bit. Precondition: bits != 0.
// std::countr_zero() cannot be translated into an nvc++ GPU accelerator region: libstdc++ implements it
// with __builtin_ctzll, and nvc++ 26.1 with the gcc-14 headers rejects that with
//   NVC++-F-0155-Compiler failed to translate accelerator region: Unsupported operation (bit: 418)
// Only this function is affected -- random.h calls std::rotl from the same header in device code -- so the
// fallback is limited to the builds that create accelerator regions. It is a binary search rather than a
// linear scan to stay cheap on that path. Note the two differ on zero (std:: gives 64, this gives 63),
// hence the precondition.
[[nodiscard]] DEVICE_FUNC constexpr auto lowest_set_bit(const std::uint64_t bits) -> int {
#if defined(__NVCOMPILER) && defined(GPU_ON)
  auto remaining = bits;
  int index = 0;
  for (auto width = 32U; width > 0U; width /= 2U) {
    if ((remaining & ((UINT64_C(1) << width) - 1U)) == 0U) {
      remaining >>= width;
      index += static_cast<int>(width);
    }
  }
  return index;
#else
  return std::countr_zero(bits);
#endif
}

// The nvc++ GPU job is the only build that instantiates the fallback, and it only compiles -- no test ever
// runs it -- so these are its whole coverage. They step through each halving width of the binary search.
static_assert(lowest_set_bit(1) == 0);
static_assert(lowest_set_bit(0b1100) == 2);
static_assert(lowest_set_bit(~UINT64_C(0)) == 0);
static_assert(lowest_set_bit(UINT64_C(1) << 1U) == 1);
static_assert(lowest_set_bit(UINT64_C(1) << 2U) == 2);
static_assert(lowest_set_bit(UINT64_C(1) << 4U) == 4);
static_assert(lowest_set_bit(UINT64_C(1) << 8U) == 8);
static_assert(lowest_set_bit(UINT64_C(1) << 16U) == 16);
static_assert(lowest_set_bit(UINT64_C(1) << 31U) == 31);
static_assert(lowest_set_bit(UINT64_C(1) << 32U) == 32);
static_assert(lowest_set_bit(UINT64_C(1) << 33U) == 33);
static_assert(lowest_set_bit(UINT64_C(1) << 62U) == 62);
static_assert(lowest_set_bit(UINT64_C(1) << 63U) == 63);
static_assert(lowest_set_bit(UINT64_C(3) << 40U) == 40);
static_assert(lowest_set_bit(~UINT64_C(0) << 17U) == 17);

#if defined(__cpp_lib_hardware_interference_size) && __cpp_lib_hardware_interference_size >= 201603
constexpr std::size_t DESTRUCTIVE_INTERFERENCE_SIZE = std::hardware_destructive_interference_size;
#else
constexpr std::size_t DESTRUCTIVE_INTERFERENCE_SIZE = 64;
#endif

// Give a hot thread-shared accumulator variable its own cache line to prevent false sharing in the CPU multithreaded
// modes (OpenMP or C++ standard parallelism on multicore). Expands to nothing in single-threaded (MPI-only) and GPU
// modes, where the cache-line contention between host threads doesn't exist and padding would only waste memory.
#if (defined(_OPENMP) || defined(STDPAR_ON)) && !defined(GPU_ON)
constexpr bool align_to_avoid_false_sharing = true;
#define ALIGNAS_AVOID_FALSE_SHARING alignas(DESTRUCTIVE_INTERFERENCE_SIZE)
#else
constexpr bool align_to_avoid_false_sharing = false;
#define ALIGNAS_AVOID_FALSE_SHARING
#endif

#ifdef _OPENMP
#define atomicadd(var, val)                  \
  {                                          \
    _Pragma("omp atomic update") var += val; \
  }

// relaxed atomic read/write for values that concurrent workers may lazily fill with identical
// values (e.g. the continuum caches in the cell cache): the atomicity makes the unsynchronised
// same-value stores well-defined without imposing any ordering
template <typename T>
[[nodiscard]] auto atomicload(T& var) -> T {
  T val{};
#pragma omp atomic read
  val = var;
  return val;
}

template <typename T, typename U>
void atomicstore(T& var, const U val) {
#pragma omp atomic write
  var = val;
}

#elifdef STDPAR_ON

template <typename T, typename U>
constexpr void atomicadd(T& var, U&& val) {
  std::atomic_ref<T>(var).fetch_add(std::forward<U>(val), std::memory_order_relaxed);
}

// relaxed atomic read/write for values that concurrent workers may lazily fill with identical
// values (e.g. the continuum caches in the cell cache): the atomicity makes the unsynchronised
// same-value stores well-defined without imposing any ordering
template <typename T>
[[nodiscard]] constexpr auto atomicload(T& var) -> T {
  return std::atomic_ref<T>(var).load(std::memory_order_relaxed);
}

template <typename T, typename U>
constexpr void atomicstore(T& var, const U val) {
  std::atomic_ref<T>(var).store(val, std::memory_order_relaxed);
}

#else

#define atomicadd(var, val) var += (val);

template <typename T>
[[nodiscard]] constexpr auto atomicload(T& var) -> T {
  return var;
}

template <typename T, typename U>
constexpr void atomicstore(T& var, const U val) {
  var = val;
}

#endif

// atomicadd() is atomic only between the threads of an OpenMP or a STDPAR build. This function is also atomic
// between the ranks of a node that add to node-shared memory. The atomic type must be lock-free, because the
// lock of another atomic type is private to each process.
template <typename T, typename U>
constexpr void atomicadd_always(T& var, U&& val) {
  static_assert(std::atomic_ref<T>::is_always_lock_free);
  std::atomic_ref<T>(var).fetch_add(std::forward<U>(val), std::memory_order_relaxed);
}

#endif
