#pragma once

#include "factor_common.hpp"

#include <functional>
#include <numeric>
#include <random>

namespace factor {

struct PollardBrentCtx {
    std::mt19937_64 rng{std::random_device{}()};
};

inline u64 pollard_rho_brent_one(u64 n, PollardBrentCtx& ctx) {
    if ((n & 1ULL) == 0) return 2;
    if (n % 3ULL == 0) return 3;

    std::uniform_int_distribution<u64> dist(2, n - 2);
    while (true) {
        u64 c = dist(ctx.rng);
        u64 y = dist(ctx.rng);
        u64 x = y;
        u64 d = 1;
        u64 r = 1;
        u64 q = 1;

        auto f = [&](u64 v) { return (mul_mod(v, v, n) + c) % n; };

        while (d == 1) {
            x = y;
            for (u64 i = 0; i < r; ++i) y = f(y);

            u64 k = 0;
            while (k < r && d == 1) {
                u64 step = std::min(r - k, 128ULL);
                for (u64 i = 0; i < step; ++i) {
                    y = f(y);
                    u64 diff = x > y ? x - y : y - x;
                    q = mul_mod(q, diff, n);
                }
                d = std::gcd(q, n);
                k += step;
            }
            r <<= 1;
        }
        if (d != n) return d;
    }
}

inline void factor_pollard_brent_rec(
    u64 n,
    std::vector<u64>& out,
    PollardBrentCtx& ctx,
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

    u64 d = pollard_rho_brent_one(n, ctx);
    factor_pollard_brent_rec(d, out, ctx, should_stop);
    factor_pollard_brent_rec(n / d, out, ctx, should_stop);
}

}  // namespace factor
