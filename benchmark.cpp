#include "factor_common.hpp"
#include "factor_fermat.hpp"
#include "factor_pollard_brent.hpp"
#include "factor_pollard_floyd.hpp"
#include "factor_trial.hpp"

#include <chrono>
#include <cstdio>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>

using namespace factor;
using Clock = std::chrono::steady_clock;

static constexpr int kNumTests = 50;
static constexpr double kSlowLimitSec = 0.2;

static u64 random_prime(std::mt19937_64& rng, u64 lo, u64 hi) {
    std::uniform_int_distribution<u64> dist(lo, hi);
    for (int tries = 0; tries < 1'000'000; ++tries) {
        u64 p = dist(rng);
        if (p < 2) continue;
        if ((p & 1ULL) == 0) ++p;
        if (p > hi) continue;
        if (is_prime_u64(p)) return p;
    }
    std::cerr << "failed to find prime in range\n";
    std::exit(1);
}

static std::vector<u64> build_test_set() {
    std::mt19937_64 rng(20260424ULL);
    std::vector<u64> tests;
    tests.reserve(kNumTests);

    for (int i = 0; i < 40; ++i) {
        u64 p = random_prime(rng, 1'000'000ULL, 4'000'000ULL);
        u64 q = random_prime(rng, 1'000'000ULL, 4'000'000ULL);
        if (p > q) std::swap(p, q);
        tests.push_back(p * q);
    }
    for (int i = 0; i < 10; ++i) {
        u64 p = random_prime(rng, 10'000'000ULL, 30'000'000ULL);
        u64 q = random_prime(rng, 10'000'000ULL, 30'000'000ULL);
        if (p > q) std::swap(p, q);
        tests.push_back(p * q);
    }
    return tests;
}

static void save_tests(const std::vector<u64>& tests, const std::string& path) {
    std::ofstream out(path);
    for (u64 n : tests) out << n << '\n';
}

static std::vector<u64> load_tests(const std::string& path) {
    std::ifstream in(path);
    if (!in) return {};
    std::vector<u64> tests;
    u64 n;
    while (in >> n) tests.push_back(n);
    return tests;
}

struct BenchRow {
    std::string name;
    int ok = 0;
    double total_ms = 0;
    bool per_number_limit = false;
};

static void run_method(
    const std::string& name,
    const std::vector<u64>& tests,
    bool per_number_limit,
    BenchRow& row,
    auto factor_fn) {
    row.name = name;
    row.per_number_limit = per_number_limit;
    row.ok = 0;
    row.total_ms = 0;

    for (u64 n : tests) {
        auto deadline = Clock::now() + std::chrono::duration<double>(kSlowLimitSec);
        auto should_stop = [&]() { return Clock::now() >= deadline; };

        std::vector<u64> factors;
        auto t0 = Clock::now();

        std::function<bool()> stop_fn =
            per_number_limit ? should_stop : std::function<bool()>([] { return false; });
        factor_fn(n, factors, stop_fn);

        auto t1 = Clock::now();
        double ms = std::chrono::duration<double, std::milli>(t1 - t0).count();
        row.total_ms += ms;

        sort_factors(factors);
        if (verify_factorization(n, factors)) ++row.ok;
    }
}

static void print_build_info() {
    std::cout << "Compiler: ";
#if defined(__VERSION__)
    std::cout << __VERSION__;
#else
    std::cout << "unknown";
#endif
    std::cout << "\nFlags (expected): -std=c++20 -O2 -pipe -Wall -Wextra -march=native\n";
    std::cout << "C++ standard: " << __cplusplus << "\n";
}

int main(int argc, char** argv) {
    if (argc > 1 && std::string(argv[1]) == "--info") {
        print_build_info();
        return 0;
    }

    const std::string data_path = "data/semiprimes.txt";
    std::vector<u64> tests = load_tests(data_path);
    if (static_cast<int>(tests.size()) != kNumTests) {
        tests = build_test_set();
        save_tests(tests, data_path);
        std::cout << "Generated " << tests.size() << " test numbers -> " << data_path << "\n\n";
    }

    PollardBrentCtx brent_ctx;
    brent_ctx.rng.seed(1);
    PollardFloydCtx floyd_ctx;
    floyd_ctx.rng.seed(2);

    std::vector<BenchRow> rows(4);

    run_method(
        "Pollard Rho (Brent) + Miller-Rabin",
        tests,
        false,
        rows[0],
        [&](u64 n, std::vector<u64>& out, const auto& stop) {
            factor_pollard_brent_rec(n, out, brent_ctx, stop);
        });

    run_method(
        "Pollard Rho (Floyd) + Miller-Rabin",
        tests,
        false,
        rows[1],
        [&](u64 n, std::vector<u64>& out, const auto& stop) {
            factor_pollard_floyd_rec(n, out, floyd_ctx, stop);
        });

    run_method(
        "Fermat factorization (limit 0.2s/number)",
        tests,
        true,
        rows[2],
        [&](u64 n, std::vector<u64>& out, const auto& stop) {
            factor_fermat_rec(n, out, stop);
        });

    run_method(
        "Trial division (limit 0.2s/number)",
        tests,
        true,
        rows[3],
        [&](u64 n, std::vector<u64>& out, const auto& stop) {
            factor_trial_rec(n, out, stop);
        });

    std::cout << std::fixed << std::setprecision(3);
    std::cout << "| Method | OK | Accuracy | Total time | Avg time |\n";
    std::cout << "|---|---:|---:|---:|---:|\n";
    for (const auto& r : rows) {
        double acc = 100.0 * r.ok / kNumTests;
        double avg = r.total_ms / kNumTests;
        std::cout << "| " << r.name << " | " << r.ok << "/" << kNumTests << " | " << acc << "% | "
                  << (r.total_ms / 1000.0) << " s | " << avg << " ms |\n";
    }

    return 0;
}
