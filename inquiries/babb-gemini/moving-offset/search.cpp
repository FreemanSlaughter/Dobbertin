// Deterministic collision search for m+2^t, m in {7,13}.
// The field arithmetic and Karatsuba routines are adapted from the companion
// weight-four-structured search. Verification uses direct field powers only.
// Input m n t field-tail ell signed-residue. Output m,n,t,tail,x,y (hex x,y).
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <immintrin.h>
#ifdef WITH_GF2X
#include <gf2x.h>
#endif
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
inline Wide clmul(U x, U y) {
    return Wide(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0));
}
struct Job {
    int m, n, t, tail, ell, s;
};

template <int W> struct Field {
    std::array<U, W> a{};
    static inline int n, r;
    static inline U tail, mask;
    static void setup(int m, int p) {
        n = m;
        tail = p;
        r = m - 64 * (W - 1);
        assert(0 < r && r <= 64 && 2 * int(std::bit_width(tail)) < n + 2);
        mask = r == 64 ? ~U(0) : (U(1) << r) - 1;
    }
    Field(U c = 0) { a[0] = c; }
    explicit operator bool() const {
        U v = 0;
        for (auto x : a)
            v |= x;
        return v;
    }
    bool operator==(const Field &v) const = default;
    Field &operator+=(Field v) {
        for (int i = 0; i < W; ++i)
            a[i] ^= v.a[i];
        return *this;
    }
    Field operator+(Field v) const {
        v += *this;
        return v;
    }
    static Field reduce(std::array<U, 2 * W> x) {
        // Fold high coefficients modulo T^n + tail, twice for these small tails.
        U extra = 0;
        for (int i = 0; i < W; ++i) {
            U q = r == 64 ? x[W + i] : (x[W + i - 1] >> r) ^ (x[W + i] << (64 - r));
            if (i == 0)
                x[W - 1] &= mask;
            Wide h = clmul(q, tail);
            x[i] ^= U(h) ^ extra;
            extra = U(h >> 64);
        }
        U q = r == 64 ? extra : (x[W - 1] >> r) ^ (extra << (64 - r));
        x[W - 1] &= mask;
        x[0] ^= U(clmul(q, tail));
        Field f;
        for (int i = 0; i < W; ++i)
            f.a[i] = x[i];
        return f;
    }
    Field operator*(Field v) const {
        std::array<U, 2 * W> z{};
        for (int i = 0; i < W; ++i)
            for (int j = 0; j < W; ++j) {
                Wide h = clmul(a[i], v.a[j]);
                z[i + j] ^= U(h);
                z[i + j + 1] ^= U(h >> 64);
            }
        return reduce(z);
    }
    Field sq() const {
        std::array<U, 2 * W> z{};
        for (int i = 0; i < W; ++i) {
            Wide h = clmul(a[i], a[i]);
            z[2 * i] = U(h);
            z[2 * i + 1] = U(h >> 64);
        }
        return reduce(z);
    }
    Field pow(int k) const {
        Field y = 1;
        for (Field x = *this; k; k >>= 1, x = x.sq())
            if (k & 1)
                y = y * x;
        return y;
    }
    Field frob(int k) const {
        Field u = *this;
        while (k--)
            u = u.sq();
        return u;
    }
    Field inv() const {
        assert(*this);
        Field z = *this;
        int m = 1;
        for (int i = int(std::bit_width(unsigned(n - 1))) - 2; i >= 0; --i) {
            z = z.frob(m) * z;
            m *= 2;
            if (((n - 1) >> i) & 1) {
                z = z.sq() * (*this);
                ++m;
            }
        }
        return z.sq();
    }
    std::string hex() const {
        std::ostringstream out;
        for (int i = W - 1; i >= 0; --i)
            out << std::setfill('0') << std::hex << std::setw(16) << a[i];
        auto s = out.str();
        return *this ? s.substr(s.find_first_not_of('0')) : "0";
    }
};

template <int W> struct Search {
    using F = Field<W>;
    using P = std::vector<F>; // ascending coefficient order

    Job j;
    Search(Job job) : j(job) {
        F::setup(j.n, j.tail);
        plans.clear();
    }
    static int len(const P &x) { return int(x.size()); }
    static void trim(P &v) {
        while (!v.empty() && !v.back())
            v.pop_back();
    }
    static F eval(const P &p, F a) {
        F v;
        for (int i = len(p) - 1; i >= 0; --i)
            v = v * a + p[i];
        return v;
    }
    static void add(P &f, const P &g, int k = 0) {
        if (len(f) < len(g) + k)
            f.resize(len(g) + k);
        for (int i = 0; i < len(g); ++i)
            f[i + k] += g[i];
        trim(f);
    }
    static void monic(P &p) {
        trim(p);
        if (!p.empty() && p.back() != 1) {
            F a = p.back().inv();
            for (auto &v : p)
                v = v * a;
        }
    }
    static P square(const P &p) {
        P q(2 * len(p));
        for (int i = 0; i < len(p); ++i)
            q[2 * i] = p[i].sq();
        trim(q);
        return q;
    }
    static void remainder(P &f, const P &g) {
        int d = len(g) - 1;
        assert(d >= 0 && g.back());
        if (len(f) <= d)
            return;
        F u = g.back() == 1 ? F(1) : g.back().inv();
        while (len(f) > d) {
            F c = f.back() * u;
            f.pop_back();
            if (c) {
                F *row = f.data() + len(f) - d;
                for (int i = 0; i < d; ++i)
                    row[i] += c * g[i];
            }
        }
        trim(f);
    }
    static P gcd(P f, P g) {
        trim(f);
        trim(g);
        while (!g.empty()) {
            remainder(f, g);
            f.swap(g);
        }
        monic(f);
        return f;
    }
    // Karatsuba. Inputs have the same padded length. The work array has 4n cells.
    static void kar(F *out, const F *x, const F *y, int n, F *work) {
        if (n <= 28) {
            std::fill(out, out + 2 * n, F(0));
            for (int i = 0; i < n; ++i)
                if (x[i])
                    for (int h = 0; h < n; ++h)
                        out[i + h] += x[i] * y[h];
            return;
        }
        assert(n % 2 == 0);
        int m = n / 2;
        F *a = work, *b = a + m, *z = b + m;
        for (int i = 0; i < m; ++i) {
            a[i] = x[i] + x[i + m];
            b[i] = y[i] + y[i + m];
        }
        kar(out, x, y, m, z + n);
        kar(out + n, x + m, y + m, m, z + n);
        kar(z, a, b, m, z + n);
        for (int i = 0; i < n; ++i)
            z[i] += out[i] + out[n + i];
        for (int i = 0; i < n; ++i)
            out[i + m] += z[i];
    }
    static P kar_mul(P x, P y) {
        int k = std::max(len(x), len(y)), factor = 1;
        while (k > 28) {
            k = (k + 1) / 2;
            factor *= 2;
        }
        int n = k * factor;
        if (!n || !len(x) || !len(y))
            return {};
        x.resize(n);
        y.resize(n);
        P out(2 * n), work(4 * n);
        kar(out.data(), x.data(), y.data(), n, work.data());
        trim(out);
        return out;
    }
    // Additive FFT over the current binary field.
    // S_i vanishes on span(1,T,...,T^(i-1)) in the coefficient field.
    // The basis polynomial of index b is the product of S_i/B_i
    // over the one bits i of b, with B_i=S_i(T^i).
    struct Plan {
        int k, N;
        std::vector<P> S, A;
        P B, I;
        F value(int i, F x) const {
            F y = 0;
            for (F c : S[i]) {
                y += c * x;
                x = x.sq();
            }
            return y;
        }
        explicit Plan(int l) : k(l), N(1 << k), S(k + 1), A(k), B(k), I(k) {
            assert(k <= F::n && k < 31);
            S[0] = {1};
            for (int i = 0; i < k; i++) {
                B[i] = value(i, 1 << i);
                I[i] = B[i].inv();
                S[i + 1].resize(i + 2);
                for (int j = 0; j <= i; j++) {
                    S[i + 1][j] += S[i][j] * B[i];
                    S[i + 1][j + 1] += S[i][j].sq();
                }
                int w = N >> (i + 1);
                A[i].resize(w);
                for (int b = 1; b < w; b *= 2) {
                    F a = value(i, b << (i + 1)) * I[i];
                    for (int t = 0; t < b; t++)
                        A[i][b + t] = A[i][t] + a;
                }
            }
        }
        // Divide by each subspace polynomial, or undo this in reverse.
        // Its proper exponents are <=half its degree, so the upper
        // coefficients used in the first loop are never overwritten.
        void convert(P &p, bool inverse) const {
            for (int i = inverse ? 0 : k - 1; i >= 0 && i < k; i += inverse ? 1 : -1) {
                int d = 1 << i;
                for (int s = 0; s < N; s += 2 * d) {
                    F *lo = p.data() + s, *hi = lo + d;
                    auto top = [&] {
                        for (int j = 0; j < i; j++) {
                            int r = 1 << j;
                            F c = S[i][j];
                            for (int t = 0; t < r; t++)
                                hi[t] += hi[d - r + t] * c;
                        }
                    };
                    if (!inverse)
                        top();
                    if (inverse)
                        for (int t = 0; t < d; t++)
                            hi[t] = hi[t] * I[i];
                    for (int j = 0; j < i; j++) {
                        int r = 1 << j;
                        F c = S[i][j];
                        for (int t = r; t < d; t++)
                            lo[t] += hi[t - r] * c;
                    }
                    if (!inverse)
                        for (int t = 0; t < d; t++)
                            hi[t] = hi[t] * B[i];
                    if (inverse)
                        top();
                }
            }
        }
        void transform(P &p, bool inverse, const P &offset = {}) const {
            for (int i = inverse ? 0 : k - 1; i >= 0 && i < k; i += inverse ? 1 : -1) {
                int d = 1 << i;
                for (int s = 0, b = 0; s < N; s += 2 * d, b++) {
                    F *lo = p.data() + s, *hi = lo + d;
                    F c = A[i][b];
                    if (!offset.empty())
                        c += offset[i];
                    if (inverse)
                        for (int t = 0; t < d; t++)
                            hi[t] += lo[t];
                    for (int t = 0; t < d; t++)
                        lo[t] += hi[t] * c;
                    if (!inverse)
                        for (int t = 0; t < d; t++)
                            hi[t] += lo[t];
                }
            }
        }
        P product(P a, P b) const {
            int h = len(a) + len(b) - 1;
            a.resize(N);
            b.resize(N);
            convert(a, false);
            convert(b, false);
            transform(a, false);
            transform(b, false);
            for (int i = 0; i < N; i++)
                a[i] = a[i] * b[i];
            transform(a, true);
            convert(a, true);
            trim(a);
            assert(len(a) <= h);
            return a;
        }
    };
    static inline std::map<int, Plan> plans;
    static Plan &fft(int h) {
        int k = std::bit_width(unsigned(h - 1));
        return plans.try_emplace(k, k).first->second;
    }
#ifdef WITH_GF2X
    // Exact binary Kronecker substitution. The gap of 128*W bits
    // prevents products of distinct coefficient indices from overlapping.
    static P packed(const P &x, const P &y) {
        auto pack = [](const P &p) {
            std::vector<U> a(2 * W * len(p));
            for (int i = 0; i < len(p); i++)
                for (int j = 0; j < W; j++)
                    a[2 * W * i + j] = p[i].a[j];
            return a;
        };
        auto a = pack(x), b = pack(y);
        std::vector<U> result(a.size() + b.size());
        int rc = gf2x_mul(result.data(), a.data(), a.size(), b.data(), b.size());
        if (rc)
            std::abort();
        P p(len(x) + len(y) - 1);
        for (int i = 0; i < len(p); i++) {
            std::array<U, 2 * W> v;
            std::copy_n(result.data() + 2 * W * i, 2 * W, v.data());
            p[i] = F::reduce(v);
        }
        trim(p);
        return p;
    }
#endif
    static P mul(const P &x, const P &y) {
        if (x.empty() || y.empty())
            return {};
        if (x.size() < y.size())
            return mul(y, x);
        if (y.size() <= 24) {
            P out(x.size() + y.size() - 1);
            for (int k = 0; k < len(y); k++)
                if (y[k])
                    for (int i = 0; i < len(x); i++)
                        out[i + k] += x[i] * y[k];
            return out;
        }
#ifdef WITH_GF2X
        if (y.size() > 60)
            return packed(x, y);
#endif
        if (y.size() > 1024 && x.size() <= 3 * y.size())
            return fft(len(x) + len(y) - 1).product(x, y);
        if (x.size() > 2 * y.size()) {
            P out;
            for (int i = 0; i < len(x); i += len(y)) {
                P v(x.begin() + i, x.begin() + std::min(i + len(y), len(x)));
                add(out, mul(v, y), i);
            }
            return out;
        }
        return kar_mul(x, y);
    }
    // Half-GCD. Return an elementary row-operation matrix reducing
    // the second degree below ceil(deg(a)/2).
    struct Matrix {
        P a = {1}, b, c, d = {1};
        void advance(const P &q) {
            a.swap(c);
            b.swap(d);
            add(c, mul(q, a));
            add(d, mul(q, b));
        }
        static P dot(const P &a, const P &x, const P &b, const P &y) {
            P v = mul(a, x);
            add(v, mul(b, y));
            return v;
        }
        void apply(P &x, P &y) const {
            P u = dot(a, x, b, y), v = dot(c, x, d, y);
            x.swap(u);
            y.swap(v);
        }
        Matrix operator*(const Matrix &r) const {
            return {dot(a, r.a, b, r.c), dot(a, r.b, b, r.d), dot(c, r.a, d, r.c),
                    dot(c, r.b, d, r.d)};
        }
    };
    static P quotient(P &p, const P &d) {
        int h = len(p) - len(d) + 1;
        assert(h > 0 && len(d) > 0);
        F a = d.back() == 1 ? F(1) : d.back().inv();
        if (h > 512 && len(d) > 512) {
            // Compute the reverse reciprocal to the required precision.
            P z = {a};
            for (int r = 1; r < h; r *= 2) {
                int s = std::min(2 * r, h);
                z = mul(P(d.rbegin(), d.rbegin() + std::min(s, len(d))), square(z));
                z.resize(s);
                trim(z);
            }
            P q = mul(P(p.rbegin(), p.rbegin() + h), z);
            q.resize(h);
            std::reverse(q.begin(), q.end());
            add(p, mul(q, d));
            assert(len(p) < len(d));
            return q;
        }
        P q(h);
        for (int i = h - 1; i >= 0; i--) {
            F r = p.back() * a;
            p.pop_back();
            q[i] = r;
            if (r)
                for (int j = 0; j < len(d) - 1; j++)
                    p[i + j] += d[j] * r;
        }
        trim(p);
        return q;
    }
    static P high(const P &p, int cut) {
        return cut >= len(p) ? P{} : P(p.begin() + cut, p.end());
    }
    static Matrix hgcd(P a, P b) {
        int m = len(a) / 2;
        assert(len(a) > len(b));
        if (len(b) <= m)
            return {};
        if (len(a) <= 192) {
            Matrix r;
            while (len(b) > m) {
                auto q = quotient(a, b);
                r.advance(q);
                a.swap(b);
            }
            return r;
        }
        Matrix r = hgcd(high(a, m), high(b, m));
        r.apply(a, b);
        assert(len(a) > len(b));
        if (len(b) <= m)
            return r;
        auto q = quotient(a, b);
        r.advance(q);
        a.swap(b);
        if (len(b) <= m)
            return r;
        int k = 2 * m - len(a) + 1;
        assert(0 <= k && k < len(a));
        Matrix t = hgcd(high(a, k), high(b, k));
        return t * r;
    }
    static P fast_gcd(P a, P b) {
        if (len(a) < len(b))
            a.swap(b);
        while (len(b) > 768) {
            if (len(a) > len(b) && len(b) > len(a) / 2) {
                Matrix r = hgcd(a, b);
                int m = len(a) / 2;
                r.apply(a, b);
                assert(len(b) <= m && len(a) > m);
                if (!len(b))
                    break;
            }
            quotient(a, b);
            a.swap(b);
        }
        return gcd(std::move(a), std::move(b));
    }
    struct Mod {
        P f, recip;
        explicit Mod(P p) : f(std::move(p)) {
            monic(f);
            if (len(f) < 512)
                return;
            P rev(f.rbegin(), f.rend());
            recip = {1};
            // In characteristic two one Newton step sends r to rev*r^2.
            for (int m = 1; m < len(f); m *= 2) {
                int h = std::min(2 * m, len(f));
                recip = mul(P(rev.begin(), rev.begin() + h), square(recip));
                recip.resize(h);
            }
        }
        void reduce(P &p) const {
            int h = len(p) - len(f) + 1;
            if (h <= 0)
                return;
            if (h < 512 || len(f) < 512) {
                remainder(p, f);
                return;
            }
            assert(h <= len(recip));
            auto q = mul(P(p.rbegin(), p.rbegin() + h), P(recip.begin(), recip.begin() + h));
            q.resize(h);
            std::reverse(q.begin(), q.end());
            add(p, mul(q, f));
            assert(len(p) < len(f));
        }
    };
    // Find all roots in the coefficient field using the binary trace.
    static void roots(P p, std::vector<F> &out) {
        monic(p);
        if (len(p) <= 1)
            return;
        if (len(p) == 2) {
            out.push_back(p[0]);
            return;
        }
        F z = 1;
        for (int i = 0; i < F::n; ++i, z = z * F(2)) {
            P h = {0, z}, tr;
            for (int k = 0; k < F::n; ++k) {
                add(tr, h);
                h = square(h);
                remainder(h, p);
            }
            auto q = gcd(p, tr);
            if (len(q) == 1 || len(q) == len(p))
                continue;
            add(tr, P{1});
            auto r = gcd(p, tr);
            assert(len(q) + len(r) == len(p) + 1);
            roots(q, out);
            roots(r, out);
            return;
        }
        assert(false);
    }
    F delta(F x) const {
        auto p = [&](F y) { return y.pow(j.m) * y.frob(j.t); };
        return p(x) + p(x + 1);
    }
    static void scale(P &p, F c) {
        for (auto &v : p)
            v = v * c;
        trim(p);
    }
    // With T=Y^2+Y represent the current point as Y+U(T)/V(T).
    // For H_d(T)=(Y+1)^d+Y^d the next correction is
    // (a+H_{m+1}(Z))/H_m(Z), Z=T+(U/V)^2+U/V.
    void step(P &U, P &V, F a) const {
        P B = square(V), A = square(U);
        add(A, B, 1);
        add(A, mul(U, V));
        P A2 = square(A), B2 = square(B);
        P A3 = mul(A, A2), B3 = mul(B, B2);
        // h = B^((m-1)/2)*H_m(A/B), k = B^((m-1)/2)*(a+H_{m+1}(A/B)).
        // H_7=1+Z+Z^3, H_8=1, H_13=1+Z+Z^2+Z^5+Z^6,
        // H_14=1+Z^2+Z^6, from H_{r+2}=H_{r+1}+Z H_r.
        P h, k;
        if (j.m == 7) {
            h = B3;
            add(h, mul(A, B2));
            add(h, A3);
            k = B3;
            scale(k, a + 1);
        } else {
            P B4 = square(B2), A4 = square(A2);
            P w = square(B3);
            h = w;
            k = w;
            scale(k, a + 1);
            P u = square(A3);
            add(u, mul(A2, B4));
            add(k, u);
            add(h, u);
            add(B4, A4);
            add(h, mul(mul(A, B), B4));
        }
        P P1 = mul(U, h);
        add(P1, mul(V, k));
        V = mul(V, h);
        U = std::move(P1);
    }
    // The two independent congruences ell*t=s and b*t=r modulo n
    // give two polynomial conditions. The second is reduced modulo the first.
    struct Equation {
        P p, q;
        int r = 0;
    };
    std::pair<Equation, Equation> relations(F x) const {
        // Choose a small positive residue from an independent relation.
        // If the first condition already comes from (1,t), start with
        // the trace equation. Only a cheaper independent row will replace it.
        int b = 1, r = j.t;
        if (j.ell == 1 && j.s > 0) {
            b = 0;
            r = j.n;
        }
        int bound = 1;
        for (int i = 1; i <= j.ell; i++)
            bound *= j.m;
        bound = j.s > 0 ? bound + (1 << j.s) - 1 : bound << (-j.s);
        for (int i = 1, d = j.m; i <= 5; i++, d *= j.m) {
            int u = (i * j.t) % j.n;
            if (u == 0 || u >= r || u * j.ell == i * j.s || d > bound || d > 28561)
                continue;
            b = i;
            r = u;
        }
        F a = delta(x);
        P U, V = {1};
        Equation A, C;
        for (int i = 1; i <= std::max(b, j.ell); i++) {
            step(U, V, a.frob(((i - 1) * j.t) % j.n));
            if (i == j.ell)
                A = {U, V, j.s};
            if (i == b)
                C = {U, V, r};
        }
        // b=0 uses A_n(T)=0, necessary because T=Y^2+Y.
        if (!b)
            C = {{}, {1}, j.n};
        return {A, C};
    }
    static P close(Equation e) {
        int r = std::abs(e.r);
        if (e.r < 0) {
            for (int i = 0; i < r; i++) {
                e.p = square(e.p);
                e.q = square(e.q);
            }
        }
        for (int i = 0; i < r; i++)
            add(e.p, e.q, 1 << i);
        return e.p;
    }
    static P ordinary(P f, const Equation &e) {
        Mod m(std::move(f));
        P z = {0, 1}, v;
        for (int i = 0; i < e.r; i++) {
            add(v, z);
            if (i + 1 < e.r) {
                z = square(z);
                m.reduce(z);
            }
        }
        P g = mul(v, e.q);
        add(g, e.p);
        return fast_gcd(std::move(m.f), std::move(g));
    }
    // Montgomery squaring in an additive FFT representation. Extend the
    // modulus f to a monic degree-N multiple F, N a power of two. The
    // radix S vanishes on an affine coset U of size N and is nonzero
    // constant on the adjacent coset V. A residue w is stored as S*w
    // mod F, by its evaluations on both U and V.
    static P accelerated(P f, const Equation &e) {
        monic(f);
        Plan &p = fft(len(f) - 1);
        int k = p.k, N = p.N;
        assert(e.r > k && k < F::n);
        F alpha = U(1) << k;
        F C = p.value(k, alpha), Ci = C.inv();
        P offs(k);
        for (int i = 0; i < k; i++)
            offs[i] = p.value(i, alpha) * p.I[i];
        P radix(N + 1), mod(N + 1);
        radix[0] = C;
        for (int i = 0; i <= k; i++)
            radix[1 << i] = p.S[k][i];
        std::copy(f.begin(), f.end(), mod.begin() + N + 1 - len(f));
        // radix = S_k+C vanishes on U, the coset with offset alpha.
        // mod + radix is the degree <N representative of the radix.
        P w = mod;
        add(w, radix);
        P first;
        add(first, w, N / 2);
        if (len(first) > N)
            quotient(first, mod);
        first.resize(N);
        w.resize(N);
        p.convert(first, false);
        p.convert(w, false);
        P a = first, b = std::move(first), fa = w, fb = std::move(w), tr(N), temp(N);
        p.transform(a, false, offs);
        p.transform(b, false);
        p.transform(fa, false, offs);
        p.transform(fb, false);
        // One simultaneous inversion of F on U.
        F prod = 1;
        for (int i = 0; i < N; i++) {
            if (!fa[i])
                return ordinary(std::move(f), e);
            temp[i] = prod;
            prod = prod * fa[i];
            fb[i] += C;
        }
        prod = prod.inv();
        for (int i = N - 1; i >= 0; i--) {
            F z = fa[i];
            fa[i] = prod * temp[i];
            prod = prod * z;
        }
        for (int i = k - 1; i < e.r; i++) {
            for (int t = 0; t < N; t++)
                tr[t] += a[t];
            if (i + 1 == e.r)
                break;
            // On U choose Q so that w^2+Q*F vanishes. The polynomial
            // (w^2+Q*F)/S has degree <N and is computed on V.
            for (int t = 0; t < N; t++)
                temp[t] = a[t].sq() * fa[t];
            p.transform(temp, true, offs);
            p.transform(temp, false);
            for (int t = 0; t < N; t++)
                b[t] = (b[t].sq() + temp[t] * fb[t]) * Ci;
            a = b;
            p.transform(a, true);
            p.transform(a, false, offs);
        }
        p.transform(tr, true, offs);
        p.convert(tr, true);
        trim(tr);
        // tr represents the tail sum of T^(2^i) multiplied by the radix
        // modulo mod. Add the low powers times that same radix.
        P low = e.p;
        for (int i = 0; i < k - 1; i++)
            add(low, e.q, 1 << i);
        P g = mul(tr, e.q);
        scale(low, C);
        add(g, low);
        scale(low, Ci);
        for (int i = 0; i <= k; i++) {
            P v = low;
            scale(v, p.S[k][i]);
            add(g, v, 1 << i);
        }
        return fast_gcd(std::move(f), std::move(g));
    }
    bool attempt(F x, F &y) const {
        auto [a, c] = relations(x);
        P f = close(std::move(a));
        F T = x.sq() + x;
        assert(len(f) > 1 && !eval(f, T));
        auto g = len(f) > 5500 && c.r > int(std::bit_width(unsigned(len(f) - 2))) + 1
                     ? accelerated(std::move(f), c)
                     : ordinary(std::move(f), c);
        assert(!eval(g, T));
        if (len(g) <= 2 || len(g) > 2000)
            return false;
        P pow = {0, 1};
        for (int i = 0; i < j.n; i++) {
            pow = square(pow);
            remainder(pow, g);
        }
        add(pow, P{0, 1});
        std::vector<F> values;
        roots(gcd(g, pow), values);
        for (auto t : values) {
            if (t == T)
                continue;
            if (j.n & 1) {
                y = 0;
                for (int i = 0; i < (j.n + 1) / 2; i++)
                    y = y.sq().sq() + t;
                if (y.sq() + y == t && delta(x) == delta(y))
                    return true;
            } else {
                P eq = {t, 1, 1}, z = {0, 1};
                for (int i = 0; i < j.n; i++) {
                    z = square(z);
                    remainder(z, eq);
                }
                add(z, P{0, 1});
                std::vector<F> pts;
                roots(gcd(eq, z), pts);
                for (auto v : pts)
                    if (delta(x) == delta(v)) {
                        y = v;
                        return true;
                    }
            }
        }
        return false;
    }
    bool solve() const {
        for (int c = 2; c <= 512; c += 2) {
            // A polynomial with only even powers is the square of an earlier trial.
            if (!(c & 0xaaaa))
                continue;
            F x = c, y;
            if (attempt(x, y)) {
                assert(x != y && x + 1 != y && delta(x) == delta(y));
                std::cout << j.m << ',' << j.n << ',' << j.t << ',' << j.tail << ','
                          << x.hex() << ',' << y.hex() << std::endl;
                return true;
            }
        }
        return false;
    }
};

int main() {
    Job j;
    while (std::cin >> j.m >> j.n >> j.t >> j.tail >> j.ell >> j.s) {
        assert(j.n >= 17 && j.n < 192 && (j.m == 7 || j.m == 13));
        assert((j.ell * j.t - j.s) % j.n == 0 && j.ell > 0 && j.ell <= 5 &&
               std::abs(j.s) < 25 && j.s != 0);
        assert(j.t > 0 && j.t < j.n && j.tail > 0);
        auto t = std::clock();
        bool ok = j.n <= 64    ? Search<1>(j).solve()
                  : j.n <= 128 ? Search<2>(j).solve()
                               : Search<3>(j).solve();
        std::cerr << "m=" << j.m << " n=" << j.n << " t=" << j.t << " time=" << std::fixed
                  << std::setprecision(3) << double(std::clock() - t) / CLOCKS_PER_SEC
                  << "\n";
        if (!ok)
            return 1;
    }
}
