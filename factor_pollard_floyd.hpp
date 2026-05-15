#pragma once

#include "factor_common.hpp"

#include <functional>
#include <numeric>
#include <random>

namespace factor {

struct PollardFloydCtx {
    std::mt19937_64 rng{std::random_device{}()};
};

inline u64 pollard_rho_floyd_one(u64 n, PollardFloydCtx& ctx) {
    if ((n & 1ULL) == 0) return 2;
    if (n % 3ULL == 0) return 3;

    std::uniform_int_distribution<u64> dist(2, n - 2);
    while (true) {
        u64 c = dist(ctx.rng);
        u64 x = dist(ctx.rng);
        u64 y = x;
        u64 d = 1;

        auto f = [&](u64 v) { return (mul_mod(v, v, n) + c) % n; };

        while (d == 1) {
            x = f(x);
            y = f(f(y));
            u64 diff = x > y ? x - y : y - x;
            d = std::gcd(diff, n);
        }
        if (d != n) return d;
    }
}

inline void factor_pollard_floyd_rec(
    u64 n,
    std::vector<u64>& out,
    PollardFloydCtx& ctx,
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

    u64 d = pollard_rho_floyd_one(n, ctx);
    factor_pollard_floyd_rec(d, out, ctx, should_stop);
    factor_pollard_floyd_rec(n / d, out, ctx, should_stop);
}

}  // namespace factor
