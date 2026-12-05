// Cut-down version of MIT-licensed UTL random module Copyright (c) 2023 Dmitri Bogdanov
// https://github.com/DmitriBogdanov/UTL/blob/master/docs/module_random.md

#ifndef RANDOM_H
#define RANDOM_H

#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <limits>
#include <optional>
#include <type_traits>
#include <vector>

#ifdef GPU_ON
#include <chrono>
#else
#include <random>
#endif

namespace utlrandom {

// Helper method to crush large uints to uint32_t,
// inspired by Melissa E. O'Neil's randutils https://gist.github.com/imneme/540829265469e673d045
template <class T>
  requires(std::is_integral_v<T> && sizeof(T) <= 8)
[[nodiscard]] constexpr auto _crush_to_uint32(T value) -> std::uint32_t {
  if constexpr (sizeof(value) <= 4) {
    return static_cast<std::uint32_t>(value);
  } else {
    std::uint64_t res = value;
    res *= 0xbc2ad017d719504d;
    return static_cast<std::uint32_t>(res ^ (res >> 32U));
  }
}

template <class ResultType>
[[nodiscard]] constexpr auto _mix_seed(ResultType seed) -> ResultType {
  std::uint64_t state = (static_cast<std::uint64_t>(seed) + 0x9E3779B97f4A7C15);
  state = (state ^ (state >> 30U)) * 0xBF58476D1CE4E5B9;
  state = (state ^ (state >> 27U)) * 0x94D049BB133111EB;
  return static_cast<ResultType>(state ^ (state >> 31U));
  // some of the 16/32-bit PRNGs have bad correlation on the successive seeds, this usually
  // can be alleviated by using a single iteration of a "good" PRNG to pre-mix the seed
}

template <class T>
constexpr T _default_seed = (std::numeric_limits<T>::max() / 2) + 1;
// an "overall decent" default seed - doesn't have too many zeroes,
// unlikely to accidentally match with a user-defined seed

// Implementation of 32-bit splitmix adopted from MurmurHash3, based on paper by Guy L. Steele,
// Doug Lea, and Christine H. Flood. 2014. "Fast splittable pseudorandom number generators"
// see http://marc-b-reynolds.github.io/shf/2017/09/27/LPRNS.html
//     https://gee.cs.oswego.edu/dl/papers/oopsla14.pdf
//     https://github.com/umireon/my-random-stuff/blob/e7b17f992955f4dbb02d4016682113b48b2f6ec1/xorshift/splitmix32.c
//
// Performance: Excellent
// Quality:     3/5
// State:       4 bytes
//
// One of the fastest 32-bit generators that requires only a single 'std::uint32_t' of state,
// making it the smallest state available. Some other PRNGs recommend using it for seeding their state.
// 32-bit version is somewhat lacking in terms of quality estimate data (relative to the widely used
// 64-bit version), however it still seems to be quite decent.
//
class SplitMix32 {
 public:
  using result_type = std::uint32_t;

 private:
  result_type s{};

 public:
  constexpr explicit SplitMix32(result_type seed = _default_seed<result_type>) noexcept { this->seed(seed); }

  [[nodiscard]] static constexpr auto min() noexcept -> result_type { return 0; }
  [[nodiscard]] static constexpr auto max() noexcept -> result_type { return std::numeric_limits<result_type>::max(); }

  constexpr void seed(result_type seed) noexcept {
    this->s = _mix_seed(seed);
    // naively seeded SplitMix32 has a horrible correlation between successive seeds, we can mostly alleviate
    // the issue by pre-mixing the seed with a single iteration of a "better" 64-bit algorithm
  }

  constexpr auto operator()() noexcept -> result_type {
    result_type result = (this->s += 0x9e3779b9);
    result = (result ^ (result >> 16U)) * 0x21f0aaad;
    result = (result ^ (result >> 15U)) * 0x735a2d97;
    return result ^ (result >> 15U);
  }
};

// Implementation of Xoshiro128++ suggested by David Blackman and Sebastiano Vigna,
// see https://prng.di.unimi.it/
//     https://prng.di.unimi.it/xoshiro128plusplus.c
//
// Performance: Good
// Quality:     4/5
// State:       16 bytes
//
// Excellent choice as a general purpose 32-bit PRNG.
// Battle-tested and provides a good statistical quality at an excellent speed.
//
class Xoshiro128PP {
 public:
  using result_type = std::uint32_t;

 private:
  std::array<result_type, 4> s{};

 public:
  constexpr explicit Xoshiro128PP(result_type seed = _default_seed<result_type>) noexcept { this->seed(seed); }

  [[nodiscard]] static constexpr auto min() noexcept -> result_type { return 0; }
  // while zero-state is considered invalid, PRNG can still produce 0 as a result
  [[nodiscard]] static constexpr auto max() noexcept -> result_type { return std::numeric_limits<result_type>::max(); }

  constexpr void seed(result_type seed) noexcept {
    SplitMix32 splitmix{seed};
    this->s[0] = splitmix();  // Xoshiro family recommends using
    this->s[1] = splitmix();  // splitmix to initialize its state
    this->s[2] = splitmix();
    this->s[3] = splitmix();
  }

  // Two SplitMix64 outputs fill the state, so distinct 64-bit seeds give distinct states
  constexpr void seed64(const std::uint64_t seedvalue) noexcept {
    const std::uint64_t z0 = _mix_seed(seedvalue);
    const std::uint64_t z1 = _mix_seed(seedvalue + 0x9E3779B97F4A7C15);
    this->s = {
        static_cast<result_type>(z0),
        static_cast<result_type>(z0 >> 32U),
        static_cast<result_type>(z1),
        static_cast<result_type>(z1 >> 32U),
    };
  }

  constexpr auto operator()() noexcept -> result_type {
    const result_type result = std::rotl(this->s[0] + this->s[3], 7U) + this->s[0];
    const result_type t = s[1] << 9U;
    this->s[2] ^= this->s[0];
    this->s[3] ^= this->s[1];
    this->s[1] ^= this->s[2];
    this->s[0] ^= this->s[3];
    this->s[2] ^= t;
    this->s[3] = std::rotl(this->s[3], 11U);
    return result;
  }

  constexpr auto operator<=>(const Xoshiro128PP&) const noexcept = default;
};

template <class Gen>
constexpr auto generate_canonical_float(Gen& gen) noexcept(noexcept(gen())) -> float {
  constexpr auto prng_min = Gen::min();
  constexpr auto prng_max = Gen::max();

  static_assert(prng_min < prng_max);

  constexpr auto prng_range = prng_max - prng_min;
  constexpr auto type_range = std::numeric_limits<typename Gen::result_type>::max();
  constexpr bool prng_is_bit_uniform = (prng_range == type_range);

  constexpr unsigned int exponent_bits_32 = 8;

  constexpr float mantissa_hex_32 = 0x1.0p-24F;  // == 2^-24, corresponds to 24 significant bits of float

  // Note 1: Note hexadecimal float literals, 'p' separates hex-base from the exponent
  // Note 2: Floats have 'mantissa_size + 1' significant bits due to the implicit leading bit of a normalised value

  static_assert(std::numeric_limits<float>::digits == 24, "Platform not supported, 'float' is expected to be 32-bit.");
  static_assert(prng_is_bit_uniform && sizeof(float) == 4 && sizeof(typename Gen::result_type) == 4);

  // 32-bit float, 32-bit uniform PRNG
  // => multiplication algorithm tweaked for 32-bit
  return (gen() >> exponent_bits_32) * mantissa_hex_32;
}

}  // namespace utlrandom

[[nodiscard]] inline auto get_rng_random_seed() -> std::int64_t {
#ifdef GPU_ON
  return utlrandom::_crush_to_uint32(std::chrono::high_resolution_clock::now().time_since_epoch().count());
#else
  return std::random_device{}();
#endif
}

using rngstate_type = utlrandom::Xoshiro128PP;

// Xoshiro128PP::seed() makes the full state from the 32-bit _mix_seed(), which can be equal for two different seeds
[[nodiscard]] inline auto ranks_have_distinct_rngstates(const std::int64_t seed_of_rank0,
                                                        const std::int64_t seed_step_per_rank, const int nranks)
    -> bool {
  std::vector<std::uint32_t> mixed_seeds;
  mixed_seeds.reserve(nranks);
  auto rank_seed = static_cast<std::uint32_t>(seed_of_rank0);
  for (int rank = 0; rank < nranks; rank++) {
    mixed_seeds.push_back(utlrandom::_mix_seed(rank_seed));
    rank_seed += static_cast<std::uint32_t>(seed_step_per_rank);
  }
  std::ranges::sort(mixed_seeds);
  return std::ranges::adjacent_find(mixed_seeds) == mixed_seeds.end();
}

// The first seed from seed_of_rank0 to seed_of_rank0 + seed_step_per_rank - 1 that gives each rank a different
// generator state and a seed inside the 32-bit range. Each later seed gives almost the same rank seeds as one of these
// seeds, so the search stops there. A seed_of_rank0 that gives a rank a seed outside the 32-bit range stops the run, so
// the search gives it back unchanged.
[[nodiscard]] inline auto get_seed_with_distinct_rank_rngstates(const std::int64_t seed_of_rank0,
                                                                const std::int64_t seed_step_per_rank, const int nranks)
    -> std::optional<std::int64_t> {
  const auto max_seed_of_rank0 =
      std::int64_t{std::numeric_limits<std::uint32_t>::max()} - (seed_step_per_rank * (nranks - 1));
  if (seed_of_rank0 > max_seed_of_rank0) {
    return seed_of_rank0;
  }
  for (auto seed = seed_of_rank0; seed < seed_of_rank0 + seed_step_per_rank && seed <= max_seed_of_rank0; seed++) {
    if (ranks_have_distinct_rngstates(seed, seed_step_per_rank, nranks)) {
      return seed;
    }
  }
  return std::nullopt;
}

inline auto rng_uniform(rngstate_type& rngstate) -> float {
  while (true) {
    // std::random can't be used in device code on nvc++ (long double not supported)
    // so use custom generator instead
#ifdef GPU_ON
    const auto zrand = utlrandom::generate_canonical_float(rngstate);
#else
    // use std::generate_canonical in CPU mode, because it seems to be faster
    const auto zrand = std::generate_canonical<float, std::numeric_limits<float>::digits>(rngstate);
#endif
    if (zrand != 1.) {
      return zrand;
    }
  }
}

inline auto rng_uniform_pos(rngstate_type& rngstate) -> float {
  while (true) {
    const auto zrand = rng_uniform(rngstate);
    if (zrand > 0) {
      return zrand;
    }
  }
}

#endif  // RANDOM_H
