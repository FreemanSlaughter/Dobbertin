// Optional generators for the plain rows and three scaled tensor searches.
// Build with C++20 and PCLMUL. The standalone verifier uses no search code.
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <vector>

using U = std::uint64_t;

template <int n, U tail> struct Field {
    static constexpr U mask = (U(1) << n) - 1;
    static U mul(U a, U b) {
        auto cl = [](U x, U y) {
            return (__uint128_t)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),
                                                     _mm_cvtsi64_si128(y), 0);
        };
        auto z = cl(a, b);
        // Here twice the degree of the tail is less than n.
        z = (z & mask) ^ cl(U(z >> n), tail);
        return U(z & mask) ^ U(cl(U(z >> n), tail));
    }
    static U sq(U x) { return mul(x, x); }
    static U frob(U x, int k) {
        for (int i = 0; i < k; ++i)
            x = sq(x);
        return x;
    }
    static U power(U a, U k) {
        U v = 1;
        for (; k; k >>= 1, a = sq(a))
            if (k & 1)
                v = mul(v, a);
        return v;
    }
};

template <int n, U tail> void plain() {
    using F = Field<n, tail>;
    constexpr int h = n / 15, bits = n <= 15 ? n : 23;
    for (int i = 1; i <= 2; ++i)
        for (int j = 1; j <= 4; ++j) {
            int u = (2 * i % 3) * 5 * h, v = (2 * j % 5) * 3 * h;
            auto deriv = [](U x, U a, U b) {
                auto term = [](U r, U s, U t) {
                    return F::mul(F::mul(r, F::sq(r)), F::mul(s, t));
                };
                return term(x, a, b) ^ term(x ^ 1, a ^ 1, b ^ 1);
            };
            U first[n], second[n];
            for (int t = 1; t < n; ++t) {
                first[t] = F::frob(U(1) << t, u);
                second[t] = F::frob(U(1) << t, v);
            }
            std::vector<U> table(1 << bits);
            U x = 0, a = 0, b = 0;
            bool found = false;
            for (U k = 0; k <= (F::mask >> 1); ++k) {
                if (k) {
                    int t = __builtin_ctzll(k) + 1;
                    x ^= U(1) << t;
                    a ^= first[t];
                    b ^= second[t];
                }
                U val = deriv(x, a, b), &slot = table[val & ((1 << bits) - 1)];
                if (slot) {
                    U y = slot - 1;
                    if (val == deriv(y, F::frob(y, u), F::frob(y, v))) {
                        assert((x ^ y) > 1);
                        std::printf("%d %d %d %lu %lu %lu\n", h, i, j, tail, x, y);
                        found = true;
                        break;
                    }
                }
                slot = x + 1;
            }
            assert(found);
        }
}

template <int h, U M> void scaled() {
    using F = Field<3 * h, M>;
    constexpr U m = F::mask;
    auto mul = F::mul;
    auto sq = F::sq;
    auto inv = [](U a) { return F::power(a, m - 1); };
    auto tau = [](U a) { return F::frob(a, 2 * h); };
    assert(tau(tau(tau(2))) == 2);
    for (U z = 2; z <= m; z += 2) {
        U t = sq(z);
        while (t >= z && (t | 1) != (z | 1))
            t = sq(t);
        if (t < z)
            continue;
        U u = tau(z), A = z ^ u;
        if (!A)
            continue;
        U v = inv(A), lam = mul(sq(z) ^ z, v), B = mul(sq(sq(z)) ^ u, v);
        if (!B)
            continue;
        U y = F::power(B, (2 * m + 1) / 3);
        assert(mul(sq(y), y) == B);
        U P = mul(y ^ mul(lam, y ^ tau(y)), inv(sq(y)));
        if (!P || tau(P) != P)
            continue;
        U b = mul(P, y);
        U k = mul(B, inv(mul(sq(b), b)));
        assert(tau(k) == k && (b ^ mul(lam, b ^ tau(b))) == sq(b));
        std::printf("%d %lu %lu %lu\n", h, z, b, k);
    }
}

int main() {
    plain<15, 3>();
    plain<45, 27>();
    scaled<5, 3>();
    scaled<9, 39>();
}
