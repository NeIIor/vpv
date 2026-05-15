#pragma once

#include "factor_common.hpp"

#include <functional>

namespace factor {

inline void factor_trial_rec(u64 n, std::vector<u64>& out, const std::function<bool()>& should_stop) {
    if (n == 1) return;
    if (should_stop && should_stop()) return;

    while ((n & 1ULL) == 0) {
        out.push_back(2);
        n /= 2;
    }
    if (n == 1) return;

    for (u64 d = 3;;) {
        if (should_stop && should_stop()) return;
        if (d * d > n) break;
        while (n % d == 0) {
            out.push_back(d);
            n /= d;
        }
        d += 2;
        if (should_stop && should_stop()) return;
    }

    if (n > 1) {
        if (is_prime_u64(n)) out.push_back(n);
        else {
            
        }
    }
}

}  // namespace factor
