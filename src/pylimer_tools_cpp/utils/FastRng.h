#pragma once

#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <type_traits>

namespace pylimer_tools {
namespace utils {

  /**
   * @brief Advance a SplitMix64 state and return the next 64-bit output.
   *
   * Standard Sebastiano Vigna SplitMix64 generator.
   *
   * @param state Mutable 64-bit generator state.
   * @return 64-bit pseudo-random output.
   */
  inline uint64_t splitMix64Next(uint64_t& state) noexcept
  {
    state += 0x9e3779b97f4a7c15ULL;
    uint64_t z = state;
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
  }

  /**
   * @brief Hash a 64-bit integer using one step of SplitMix64.
   *
   * @param x Input 64-bit value.
   * @return Mixed 64-bit hash value.
   */
  inline uint64_t splitMix64Hash(uint64_t x) noexcept
  {
    return splitMix64Next(x);
  }

  /**
   * @brief Fast 256-bit xoshiro256** uniform random bit generator.
   *
   * Implements the Blackman-Vigna xoshiro256** algorithm and satisfies
   * std::uniform_random_bit_generator.
   */
  class Xoshiro256StarStar
  {
  public:
    using result_type = uint64_t;

    /**
     * @brief Minimum possible output value.
     */
    static constexpr uint64_t min() noexcept { return 0; }

    /**
     * @brief Maximum possible output value.
     */
    static constexpr uint64_t max() noexcept
    {
      return std::numeric_limits<uint64_t>::max();
    }

    /**
     * @brief Construct and seed the generator from a 64-bit seed via
     * SplitMix64.
     *
     * @param seed 64-bit initial seed.
     */
    explicit Xoshiro256StarStar(const uint64_t seed) noexcept
    {
      uint64_t smState = seed;
      this->s_[0] = splitMix64Next(smState);
      this->s_[1] = splitMix64Next(smState);
      this->s_[2] = splitMix64Next(smState);
      this->s_[3] = splitMix64Next(smState);
    }

    /**
     * @brief Generate the next 64-bit pseudo-random integer.
     *
     * @return Next 64-bit output.
     */
    inline uint64_t next() noexcept
    {
      const uint64_t result = std::rotl(this->s_[1] * 5ULL, 7) * 9ULL;
      const uint64_t t = this->s_[1] << 17;

      this->s_[2] ^= this->s_[0];
      this->s_[3] ^= this->s_[1];
      this->s_[1] ^= this->s_[2];
      this->s_[0] ^= this->s_[3];

      this->s_[2] ^= t;
      this->s_[3] = std::rotl(this->s_[3], 45);

      return result;
    }

    /**
     * @brief Generate the next 64-bit pseudo-random integer.
     *
     * @return Next 64-bit output.
     */
    inline uint64_t operator()() noexcept { return this->next(); }

    /**
     * @brief Sample a double uniformly in [0, 1).
     */
    inline double uniform01() noexcept
    {
      return static_cast<double>(this->next() >> 11) *
             (1.0 / 9007199254740992.0);
    }

    /**
     * @brief Sample a double uniformly in [-1, 1).
     */
    inline double uniformMinusOneToOne() noexcept
    {
      return static_cast<double>(static_cast<int64_t>(this->next()) >> 11) *
             (1.0 / 4503599627370496.0);
    }

    /**
     * @brief Sample a double uniformly in [-0.5, 0.5).
     */
    inline double uniformMinusHalfToHalf() noexcept
    {
      return this->uniform01() - 0.5;
    }

    /**
     * @brief Sample an unbiased integer uniformly in [0, bound).
     *
     * @param bound Exclusive upper bound (returns 0 if bound <= 1).
     * @return Integer in [0, bound).
     */
    inline uint64_t uniformBounded(const uint64_t bound) noexcept
    {
      if (bound <= 1ULL) {
        return 0ULL;
      }
#ifdef __SIZEOF_INT128__
      __uint128_t m = static_cast<__uint128_t>(this->next()) *
                      static_cast<__uint128_t>(bound);
      uint64_t l = static_cast<uint64_t>(m);
      if (l < bound) {
        const uint64_t t = (0ULL - bound) % bound;
        while (l < t) {
          m = static_cast<__uint128_t>(this->next()) *
              static_cast<__uint128_t>(bound);
          l = static_cast<uint64_t>(m);
        }
      }
      return static_cast<uint64_t>(m >> 64);
#else
      const uint64_t limit = ~uint64_t{ 0 } - (~uint64_t{ 0 } % bound);
      uint64_t r = this->next();
      while (r >= limit) {
        r = this->next();
      }
      return r % bound;
#endif
    }

  private:
    std::array<uint64_t, 4> s_{};
  };

  static_assert(std::uniform_random_bit_generator<Xoshiro256StarStar>);

  /**
   * @brief Sample a double uniformly in [0, 1) from any URBG.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline double uniform01(Rng& rng)
  {
    if constexpr (std::is_same_v<Rng, Xoshiro256StarStar>) {
      return rng.uniform01();
    } else {
      return std::uniform_real_distribution<double>(0.0, 1.0)(rng);
    }
  }

  /**
   * @brief Sample a double uniformly in [-1, 1) from any URBG.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline double uniformMinusOneToOne(Rng& rng)
  {
    if constexpr (std::is_same_v<Rng, Xoshiro256StarStar>) {
      return rng.uniformMinusOneToOne();
    } else {
      return std::uniform_real_distribution<double>(-1.0, 1.0)(rng);
    }
  }

  /**
   * @brief Sample a double uniformly in [-0.5, 0.5) from any URBG.
   */
  template<typename Rng>
    requires std::uniform_random_bit_generator<Rng>
  inline double uniformMinusHalfToHalf(Rng& rng)
  {
    if constexpr (std::is_same_v<Rng, Xoshiro256StarStar>) {
      return rng.uniformMinusHalfToHalf();
    } else {
      return std::uniform_real_distribution<double>(-0.5, 0.5)(rng);
    }
  }

  /**
   * @brief Stateful Marsaglia polar normal sampler caching the spare variate.
   */
  class FastNormalSampler
  {
  public:
    /**
     * @brief Sample a normally distributed value N(mean, stddev^2).
     *
     * @tparam Rng Uniform random bit generator type.
     * @param rng Random number generator.
     * @param mean Distribution mean.
     * @param stddev Distribution standard deviation.
     * @return Normal variate.
     */
    template<typename Rng>
      requires std::uniform_random_bit_generator<Rng>
    inline double sample(Rng& rng, const double mean, const double stddev)
    {
      if (this->hasSpare_) {
        this->hasSpare_ = false;
        return mean + stddev * this->spare_;
      }

      double v1 = 0.0;
      double v2 = 0.0;
      double s = 0.0;
      do {
        v1 = uniformMinusOneToOne(rng);
        v2 = uniformMinusOneToOne(rng);
        s = v1 * v1 + v2 * v2;
      } while (s >= 1.0 || s == 0.0);

      const double mul = std::sqrt(-2.0 * std::log(s) / s);
      this->spare_ = v2 * mul;
      this->hasSpare_ = true;
      return mean + stddev * (v1 * mul);
    }

  private:
    bool hasSpare_ = false;
    double spare_ = 0.0;
  };

}
}
