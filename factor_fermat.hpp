#pragma once

#include "factor_common.hpp"

#include <functional>
#include <limits>

namespace factor {

inline bool fermat_find_split(u64 n, u64& p, u64& q, const std::function<bool()>& should_stop) {
    if ((n & 1ULL) == 0) {
        p = 2;
        q = n / 2;
        return true;
    }

    u64 a = isqrt_u128(n);
    if (static_cast<u128>(a) * a < n) ++a;

    while (true) {
        if (should_stop && should_stop()) return false;

        u128 b2 = static_cast<u128>(a) * a - n;
        if (b2 <= std::numeric_limits<u64>::max()) {
            u64 root;
            if (is_perfect_square_u64(static_cast<u64>(b2), &root)) {
                u64 b = root;
                p = a > b ? a - b : b - a;
                q = a + b;
                if (p > 1 && q > 1 && p * q == n) return true;
            }
        }
        ++a;
        if (a >= n) return false;
    }
}

inline void factor_fermat_rec(
    u64 n,
    std::vector<u64>& out,
    const std::function<bool()>& should_stop) {
    if (n == 1) return;
    if (should_stop && should_stop()) return;

    trial_divide_small(n, out);
    if (n == 1) return;
    if (should_stop && should_stop()) return;

    if (is_prime_u64(n)) {
        out.push_back(n);
        return;
    }

    u64 p = 0, q = 0;
    if (!fermat_find_split(n, p, q, should_stop)) return;

    if (p > q) std::swap(p, q);
    factor_fermat_rec(p, out, should_stop);
    factor_fermat_rec(q, out, should_stop);
}

}  // namespace factor
