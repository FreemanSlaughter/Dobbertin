// Local sieve and exact derivative census. No third-party libraries.
// Output one row per orbit of locally admissible powers in composite degrees.
#pragma once
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <tuple>
#include <utility>
#include <vector>

namespace local_rank {
using U = std::uint32_t;
using Wide = std::uint64_t;
using std::vector;

inline U rotate(U a, int n) { return (a >> 1) | ((a & 1) << (n - 1)); }

inline U inverse(U a, U m) {
    std::int64_t x = 0, y = 1, r = m, s = a;
    while (s) {
        auto q = r / s;
        std::tie(x, y) = std::pair{y, x - q * y};
        std::tie(r, s) = std::pair{s, r - q * s};
    }
    assert(r == 1);
    return (x + m) % m;
}
inline U canonical(U d, int n) {
    U M = (1u << n) - 1, best = d;
    auto visit = [&](U a) {
        for (int k = 0; k < n; ++k, a = rotate(a, n))
            best = std::min(best, a);
    };
    visit(d);
    if (std::gcd(d, M) == 1)
        visit(inverse(d, M));
    return best;
}

struct Result {
    U rank, exact2;
};

struct Field {
    int n;
    U q, M;
    struct Input {
        U a, b, len;
    };                              // logs and Frobenius period of a pair
    vector<U> power, label, length; // Frobenius orbits on values
    vector<Input> pairs;
    explicit Field(int n) : n(n), q(1u << n), M(q - 1), power(M), label(q, q) {
        constexpr U tails[] = {0,  0,  3, 3,  3, 5,  3,  3, 29, 17, 9,  5, 83,
                               27, 43, 3, 45, 9, 39, 39, 9, 5,  3,  33, 27};
        vector<U> log(q, q);
        U z = 1;
        for (U i = 0; i < M; ++i) {
            assert(z && log[z] == q);
            log[z] = i;
            power[i] = z;
            z <<= 1;
            if (z >= q)
                z ^= q | tails[n];
        }
        assert(z == 1); // the nonzeros form one multiplicative cycle
        auto sq = [&](U x) { return x ? power[2 * log[x] % M] : 0u; };
        for (U v = 0; v < q; ++v)
            if (label[v] == q) {
                U w = v, k = 0;
                do {
                    label[w] = length.size();
                    w = sq(w);
                    ++k;
                } while (w != v);
                length.push_back(k);
            }
        vector<bool> seen(q / 2);
        U count = 1;
        for (U x = 2; x < q; x += 2)
            if (!seen[x / 2]) {
                U w = x, k = 0;
                do {
                    seen[w / 2] = true;
                    w = sq(w) & ~1u;
                    ++k;
                } while (w != x);
                pairs.push_back({log[x], log[x + 1], k});
                count += k;
            }
        assert(count == q / 2);
    }
    Result rank(U d) const {
        vector<U> sizes(length.size());
        sizes[label[1]] = 1; // {0,1}
        for (auto [a, b, t] : pairs) {
            U v = power[Wide(d) * a % M] ^ power[Wide(d) * b % M];
            sizes[label[v]] += t;
        }
        U rank = 0, exact2 = 0;
        for (U i = 0; i < length.size(); ++i) {
            U l = length[i];
            assert(sizes[i] % l == 0);
            U r = sizes[i] / l;
            if (r & 1)
                rank += l;
            if (r == 2)
                exact2 += l;
        }
        return {rank, exact2};
    }
};

inline int run(int first, int last) {
    if (first < 4 || first > last || last > 24)
        return 2;
    std::cout << "n,d,run,W,N2\n";
    vector<vector<bool>> apn(last + 1);
    apn[2] = {true, false, false};
    for (int n = 3; n <= last; ++n) {
        vector<int> divisors;
        for (int m = 2; m < n; ++m)
            if (n % m == 0)
                divisors.push_back(m);
        bool print = n >= first && !divisors.empty();
        bool cache = 2 * n <= last;
        if (!print && !cache)
            continue;
        Field f(n);
        if (cache)
            apn[n].resize(f.M);
        U required = n % 2 ? 1 : 3;
        vector<U> classes;
        auto consider = [&](U d) {
            if (!d || std::gcd(d, f.M) != required)
                return;
            for (int m : divisors)
                if (!apn[m][d % ((1u << m) - 1)])
                    return;
            if (canonical(d, n) == d)
                classes.push_back(d);
        };
        if (divisors.empty()) {
            for (U d = 1; d < f.M; ++d)
                consider(d);
        } else {
            int m = divisors.back();
            U step = (1u << m) - 1;
            for (U r = 0; r < step; ++r)
                if (apn[m][r])
                    for (U d = r; d < f.M; d += step)
                        consider(d);
            std::sort(classes.begin(), classes.end());
        }
        vector<U> runs;
        for (int t = 1; t < n; ++t)
            runs.push_back(canonical((1u << t) - 1, n));
        vector<Result> results(classes.size());
#ifdef _OPENMP
#pragma omp parallel for schedule(static)
#endif
        for (int i = 0; i < int(classes.size()); ++i)
            results[i] = f.rank(classes[i]);
        for (U i = 0; i < classes.size(); ++i) {
            U d = classes[i];
            auto [rank, exact2] = results[i];
            bool single = std::find(runs.begin(), runs.end(), d) != runs.end();
            if (print)
                std::cout << n << ',' << d << ',' << single << ',' << rank << ',' << exact2 << '\n';
            if (cache && rank == f.q / 2) {
                auto mark = [&](U r) {
                    for (int i = 0; i < n; ++i, r = rotate(r, n))
                        apn[n][r] = true;
                };
                mark(d);
                if (required == 1)
                    mark(inverse(d, f.M));
            }
        }
    }
    return 0;
}
} // namespace local_rank
