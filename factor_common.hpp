#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <vector>

namespace factor {

using u64 = std::uint64_t;
using u128 = __uint128_t;

inline u64 mul_mod(u64 a, u64 b, u64 mod) {
    return static_cast<u64>((static_cast<u128>(a) * b) % mod);
}

inline u64 pow_mod(u64 a, u64 e, u64 mod) {
    u64 r = 1 % mod;
    a %= mod;
    while (e) {
        if (e & 1) r = mul_mod(r, a, mod);
        a = mul_mod(a, a, mod);
        e >>= 1;
    }
    return r;
}

inline bool is_prime_u64(u64 n) {
    if (n < 2) return false;
    for (u64 p : {2ULL, 3ULL, 5ULL, 7ULL, 11ULL, 13ULL, 17ULL, 19ULL, 23ULL, 29ULL, 31ULL, 37ULL}) {
        if (n % p == 0) return n == p;
    }
    u64 d = n - 1, s = 0;
    while ((d & 1) == 0) {
        d >>= 1;
        ++s;
    }
    for (u64 a : {2ULL, 325ULL, 9375ULL, 28178ULL, 450775ULL, 9780504ULL, 1795265022ULL}) {
        if (a % n == 0) continue;
        u64 x = pow_mod(a, d, n);
        if (x == 1 || x == n - 1) continue;
        bool composite = true;
        for (u64 r = 1; r < s; ++r) {
            x = mul_mod(x, x, n);
            if (x == n - 1) {
                composite = false;
                break;
            }
        }
        if (composite) return false;
    }
    return true;
}

inline u64 isqrt_u128(u128 x) {
    u64 r = static_cast<u64>(std::sqrt(static_cast<long double>(x)));
    while (static_cast<u128>(r + 1) * (r + 1) <= x) ++r;
    while (static_cast<u128>(r) * r > x) --r;
    return r;
}

inline bool is_perfect_square_u64(u64 x, u64* root = nullptr) {
    u64 r = isqrt_u128(x);
    if (static_cast<u128>(r) * r != x) return false;
    if (root) *root = r;
    return true;
}

inline void trial_divide_small(u64& n, std::vector<u64>& out) {
  auto push = [&](u64 p) {
      while (n % p == 0) {
          out.push_back(p);
          n /= p;
      }
  };
  push(2);
  push(3);
  for (u64 d = 5; d * d <= n; d += 4) {
      push(d);
      if (d + 2 <= n / (d + 2)) push(d + 2);
  }
}

inline bool verify_factorization(u64 n, const std::vector<u64>& factors) {
    if (n == 1) return factors.empty();
    u128 prod = 1;
    for (u64 f : factors) {
        if (f < 2 || !is_prime_u64(f)) return false;
        prod *= f;
        if (prod > n) return false;
    }
    return prod == n;
}

inline void sort_factors(std::vector<u64>& f) {
    std::sort(f.begin(), f.end());
}

}  // namespace factor
