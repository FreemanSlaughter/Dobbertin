// Deterministic quartic progression witnesses. See README.md for the quotient.
// Input lines contain n, t, b in decimal separated by spaces.
// Output uses the witness CSV format with x and y in hexadecimal.
#include <bit>
#include <utility>
#ifdef WITH_GF2X
#include <gf2x.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <immintrin.h>
#include <vector>

using U = __uint128_t;
using W = std::uint64_t;
using Poly = std::vector<U>;
using Sparse = std::vector<std::pair<int, U>>;
void trim(Poly &f) {
    while (!f.empty() && !f.back())
        f.pop_back();
}
void hex(U x) {
    if (x >> 64)
        printf("%lx%016lx", W(x >> 64), W(x));
    else
        printf("%lx", W(x));
}

template <int N, int P> struct Field {
    static constexpr U mask = (U(1) << N) - 1;
    // The third product limb has degree at most 2N-130. Fold it
    // at degree 128, then fold the remaining high part at degree N.
    static_assert(N > 64 && N <= 89 && P < 256 && int(std::bit_width(unsigned(P))) <= 2 * N - 128);
    static U mul(U x, U y) {
        __m128i a = (__m128i)x, b = (__m128i)y;
        auto ell = _mm_clmulepi64_si128(a, b, 0);
        auto mid = _mm_xor_si128(_mm_clmulepi64_si128(a, b, 1), _mm_clmulepi64_si128(a, b, 16));
        auto hi = _mm_xor_si128(_mm_clmulepi64_si128(a, b, 17), _mm_srli_si128(mid, 8));
        auto tail = _mm_cvtsi64_si128(P);
        auto h = _mm_clmulepi64_si128(hi, tail, 0);
        auto z = _mm_xor_si128(ell, _mm_slli_si128(mid, 8));
        z = _mm_xor_si128(z, _mm_xor_si128(_mm_slli_epi64(h, 128 - N),
                                           _mm_slli_si128(_mm_srli_epi64(h, N - 64), 8)));
        auto q = _mm_srli_epi64(_mm_srli_si128(z, 8), N - 64);
        return U(_mm_xor_si128(_mm_and_si128(z, (__m128i)mask), _mm_clmulepi64_si128(q, tail, 0)));
    }
    static U sq(U x) { return mul(x, x); }
    static U frob(U x, int t) {
        while (t--)
            x = sq(x);
        return x;
    }
    static U inv(U x) {
        assert(x);
        U y = x;
        for (int i = 1; i < N - 1; ++i)
            y = mul(sq(y), x);
        return sq(y);
    }
    static U half(U x) {
        U r = x;
        for (int i = 1; i <= (N - 1) / 2; ++i)
            r = x ^ sq(sq(r));
        return r;
    }
    static U deriv(U x, int t) {
        U a = 1, b = 1;
        for (int i = 0; i < 4; ++i) {
            a = mul(a, x);
            b = mul(b, x ^ 1);
            x = frob(x, t);
        }
        return a ^ b;
    }
    // Reduce x^(2^i) to A(S) + beta*x^2 + gamma*x. The four
    // translations force their sum to have only the constant part.
    static Poly build(int t, U b) {
        U d = sq(b) ^ b, beta = 0, gamma = 1;
        std::array<Sparse, 4> A;
        std::array<U, 4> B, C;
        Sparse cur;
        for (int i = 0; i <= 3 * t; ++i) {
            if (i % t == 0) {
                A[i / t] = cur;
                B[i / t] = beta;
                C[i / t] = frob(b, i);
            }
            for (auto &[k, x] : cur) {
                k *= 2;
                x = sq(x);
            }
            if (beta)
                cur.emplace_back(1, sq(beta));
            U temp = sq(gamma) ^ mul(sq(beta), d ^ 1);
            gamma = mul(sq(beta), d);
            beta = temp;
        }
        int deg = ((1 << (3 * t)) + (1 << (2 * t))) / 4;
        Poly f(deg + 1);
        // The complement of the subset supplies the four shift products.
        // In a quadratic term only beta_i*beta_j*x^4 contributes
        // another nonzero constant part after reducing modulo S_b(x)-S.
        for (int subset = 0; subset < 16; ++subset) {
            if (__builtin_popcount(subset) > 2)
                continue;
            U coeff = 1, r = 1, s = 1;
            for (int i = 0; i < 4; ++i)
                if (!(subset >> i & 1)) {
                    r = mul(r, C[i]);
                    s = mul(s, C[i] ^ 1);
                }
            coeff ^= r ^ s;
            if (!subset)
                f[0] = coeff;
            else if ((subset & (subset - 1)) == 0) {
                for (auto [i, x] : A[__builtin_ctz(subset)])
                    f[i] ^= mul(coeff, x);
            } else {
                int left = __builtin_ctz(subset), right = __builtin_ctz(subset & (subset - 1));
                f[1] ^= mul(coeff, mul(B[left], B[right]));
                for (auto [i, x] : A[left])
                    for (auto [j, y] : A[right])
                        f[i + j] ^= mul(coeff, mul(x, y));
            }
        }
        assert(f.back());
        for (U x : {U(0), U(7), U(17), mask}) {
            U z = sq(x) ^ x, w = mul(z, z ^ d), r = 0;
            for (int i = deg; i >= 0; --i)
                r = mul(r, w) ^ f[i];
            assert(r == (deriv(x, t) ^ deriv(x ^ b, t)));
        }
        U a = inv(f.back());
        for (auto &v : f)
            v = mul(a, v);
        return f;
    }
    static Poly square_rem(const Poly &a, const Sparse &lower, int deg) {
        Poly r(2 * deg);
        for (int i = 0; i < int(a.size()); ++i)
            r[2 * i] = sq(a[i]);
        for (int i = deg - 2; i >= 0; --i) {
            U c = r[deg + i];
            if (!c)
                continue;
            for (auto &[j, v] : lower)
                r[i + j] ^= mul(c, v);
        }
        r.resize(deg);
        trim(r);
        return r;
    }
    static Poly gcd(Poly a, Poly b) {
        trim(a);
        trim(b);
        while (!b.empty()) {
            U u = inv(b.back());
            while (a.size() >= b.size()) {
                U c = mul(a.back(), u);
                int d = a.size() - b.size();
                for (int i = 0; i < int(b.size()) - 1; ++i)
                    a[i + d] ^= mul(b[i], c);
                a.pop_back();
                trim(a);
            }
            std::swap(a, b);
        }
        return a;
    }
#ifdef WITH_GF2X
    // Adapted from ../../moving-bit/search.cpp. Three 64-bit limbs per
    // coefficient suffice here as the largest product degree is 176.
    static Poly product(const Poly &f, const Poly &g) {
        if (f.empty() || g.empty())
            return {};
        if (f.size() < g.size())
            return product(g, f);
        Poly out(f.size() + g.size() - 1);
        if (g.size() < 80) {
            for (int j = 0; j < int(g.size()); ++j)
                if (g[j])
                    for (int i = 0; i < int(f.size()); ++i)
                        out[i + j] ^= mul(f[i], g[j]);
            return out;
        }
        auto pack = [](const Poly &p) {
            std::vector<W> z(3 * p.size());
            for (int i = 0; i < int(p.size()); ++i) {
                z[3 * i] = W(p[i]);
                z[3 * i + 1] = W(p[i] >> 64);
            }
            return z;
        };
        auto a = pack(f), b = pack(g);
        std::vector<W> c(a.size() + b.size());
        if (gf2x_mul(c.data(), a.data(), a.size(), b.data(), b.size()))
            std::abort();
        auto low_mul = [](W v) {
            return U(_mm_clmulepi64_si128(_mm_cvtsi64_si128(v), _mm_cvtsi64_si128(P), 0));
        };
        for (int i = 0; i < int(out.size()); ++i) {
            U z = U(c[3 * i]) ^ (U(c[3 * i + 1]) << 64) ^ (low_mul(c[3 * i + 2]) << (128 - N));
            out[i] = (z & mask) ^ low_mul(W(z >> N));
        }
        return out;
    }
    static void add(Poly &x, const Poly &y) {
        if (x.size() < y.size())
            x.resize(y.size());
        for (int i = 0; i < int(y.size()); ++i)
            x[i] ^= y[i];
        trim(x);
    }
    struct Matrix {
        Poly a = {1}, b, c, d = {1};
        static Poly dot(const Poly &a, const Poly &x, const Poly &b, const Poly &y) {
            Poly u = product(a, x);
            add(u, product(b, y));
            return u;
        }
        void advance(const Poly &q) {
            a.swap(c);
            b.swap(d);
            add(c, product(q, a));
            add(d, product(q, b));
        }
        void apply(Poly &x, Poly &y) const {
            Poly u = dot(a, x, b, y), v = dot(c, x, d, y);
            x.swap(u);
            y.swap(v);
        }
        Matrix operator*(const Matrix &m) const {
            return {dot(a, m.a, b, m.c), dot(a, m.b, b, m.d), dot(c, m.a, d, m.c),
                    dot(c, m.b, d, m.d)};
        }
    };
    static Poly divide(Poly &x, const Poly &y) {
        assert(!y.empty() && x.size() >= y.size());
        Poly q(x.size() - y.size() + 1);
        U v = inv(y.back());
        for (int i = int(q.size()) - 1; i >= 0; --i) {
            U c = mul(v, x.back());
            x.pop_back();
            q[i] = c;
            if (c)
                for (int j = 0; j < int(y.size()) - 1; ++j)
                    x[i + j] ^= mul(c, y[j]);
        }
        trim(x);
        return q;
    }
    static Poly high(const Poly &x, int k) {
        assert(k >= 0);
        return int(x.size()) <= k ? Poly{} : Poly(x.begin() + k, x.end());
    }
    // Find a matrix of Euclidean steps reducing the second degree
    // below ceil(deg(x)/2). All signs are positive in characteristic two.
    static Matrix half_gcd(Poly x, Poly y) {
        assert(x.size() > y.size());
        int m = x.size() / 2;
        if (int(y.size()) <= m)
            return {};
        if (x.size() <= 192) {
            Matrix r;
            while (int(y.size()) > m) {
                r.advance(divide(x, y));
                x.swap(y);
            }
            return r;
        }
        Matrix r = half_gcd(high(x, m), high(y, m));
        r.apply(x, y);
        if (int(y.size()) <= m)
            return r;
        r.advance(divide(x, y));
        x.swap(y);
        if (int(y.size()) <= m)
            return r;
        int k = 2 * m - int(x.size()) + 1;
        return half_gcd(high(x, k), high(y, k)) * r;
    }
    static Poly fast_gcd(Poly x, Poly y) {
        trim(y);
        while (y.size() > 768) {
            if (x.size() > y.size() && y.size() > x.size() / 2) {
                auto m = x.size() / 2;
                half_gcd(x, y).apply(x, y);
                assert(y.size() <= m && x.size() > m);
                if (y.empty())
                    break;
            }
            divide(x, y);
            x.swap(y);
        }
        return gcd(std::move(x), std::move(y));
    }
#endif
    static Sparse terms(const Poly &f) {
        Sparse lower;
        for (int i = 0; i < int(f.size()) - 1; ++i)
            if (f[i])
                lower.emplace_back(i, f[i]);
        return lower;
    }
    // Split the squarefree gcd by the nondegenerate trace pairing.
    static std::vector<U> allroots(Poly f) {
        int deg = f.size() - 1;
        if (deg == 0)
            return {};
        U a = inv(f.back());
        for (auto &v : f)
            v = mul(a, v);
        if (deg == 1)
            return {f[0]};
        auto lower = terms(f);
        for (int j = 0; j < N; ++j) {
            Poly h(deg), r = {0, U(1) << j};
            for (int i = 0; i < N; ++i) {
                for (int k = 0; k < int(r.size()); ++k)
                    h[k] ^= r[k];
                r = square_rem(r, lower, deg);
            }
            Poly left = gcd(f, h);
            if (left.size() == f.size() || left.size() == 1)
                continue;
            h[0] ^= 1;
            Poly right = gcd(f, h);
            auto out = allroots(left), other = allroots(right);
            out.insert(out.end(), other.begin(), other.end());
            return out;
        }
        abort();
    }
    static bool solve(int t, U b) {
        auto start = std::clock();
        Poly f = build(t, b);
        auto lower = terms(f);
        int deg = f.size() - 1;
        fprintf(stderr, "n=%d t=%d b=%lu deg=%d sparse=%lu\n", N, t, W(b), deg, lower.size());
        Poly r = {0, 1};
        for (int j = 0; j < N; ++j)
            r = square_rem(r, lower, deg);
        r.resize(std::max<size_t>(r.size(), 2));
        r[1] ^= 1;
        fprintf(stderr, "squares %.2fs\n", double(std::clock() - start) / CLOCKS_PER_SEC);
#ifdef WITH_GF2X
        auto g = fast_gcd(std::move(f), std::move(r));
#else
        auto g = gcd(std::move(f), std::move(r));
#endif
        fprintf(stderr, "gcd degree %d total %.2fs\n", int(g.size() - 1),
                double(std::clock() - start) / CLOCKS_PER_SEC);
        U d = sq(b) ^ b;
        for (U w : allroots(g)) {
            U z = mul(d, half(mul(w, inv(sq(d)))));
            U x = half(z);
            if (mul(sq(x) ^ x, sq(x) ^ x ^ d) != w)
                continue;
            assert(deriv(x, t) == deriv(x ^ b, t));
            printf("%d,%d,%d,", N, t, P);
            hex(x);
            printf(",");
            hex(x ^ b);
            puts("");
            fflush(stdout);
            return true;
        }
        return false;
    }
};
int main() {
    int n, t, b;
    while (std::scanf("%d%d%d", &n, &t, &b) == 3) {
        if (t < 1 || t > 8 || b < 2)
            return 2;
        bool ok = false;
        switch (n) {
        case 67:
            ok = Field<67, 39>::solve(t, b);
            break;
        case 71:
            ok = Field<71, 43>::solve(t, b);
            break;
        case 73:
            ok = Field<73, 29>::solve(t, b);
            break;
        case 79:
            ok = Field<79, 29>::solve(t, b);
            break;
        case 89:
            ok = Field<89, 105>::solve(t, b);
            break;
        case 83:
            ok = Field<83, 149>::solve(t, b);
            break;
        default:
            return 2;
        }
        if (!ok)
            return 1;
    }
}
