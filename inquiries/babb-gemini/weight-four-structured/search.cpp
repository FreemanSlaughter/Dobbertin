// Optional witness generator. Input lines contain n,t,field tail,ell,b,s with
// b = +/-t mod n and ell*b = s mod n. Output lists hexadecimal field elements.
// Mathematical verification uses only direct powers, independently of this file.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <immintrin.h>
#include <iomanip>
#include <iostream>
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
    int n, t, tail, ell, b, s;
};

template <int W> struct Field {
    std::array<U, W> a{};
    static inline int n, r;
    static inline U tail, mask;
    static void setup(int m, int p) {
        n = m;
        tail = p;
        r = m - 64 * (W - 1);
        assert(0 < r && r < 64 && 2 * int(std::bit_width(tail)) < n + 2);
        mask = (U(1) << r) - 1;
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
            U q = (x[W + i - 1] >> r) ^ (x[W + i] << (64 - r));
            if (i == 0)
                x[W - 1] &= mask;
            Wide h = clmul(q, tail);
            x[i] ^= U(h) ^ extra;
            extra = U(h >> 64);
        }
        U q = (x[W - 1] >> r) ^ (extra << (64 - r));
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
    using P = std::vector<F>;   // ascending coefficient order
    using Biv = std::vector<P>; // first index is degree in y
    Job j;
    Search(Job job) : j(job) { F::setup(j.n, j.tail); }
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
    // The sizes include the specified leading coefficients even when zero.
    static F resultant(P f, P g) {
        int a = len(f), b = len(g);
        trim(f);
        trim(g);
        if (!len(f) || !len(g) || (len(f) < a && len(g) < b))
            return 0;
        F z = f.back().pow(b - len(g)) * g.back().pow(a - len(f));
        if (len(f) < len(g))
            f.swap(g);
        while (len(g) > 1) {
            int d = len(f);
            remainder(f, g);
            if (!len(f))
                return 0;
            z = z * g.back().pow(d - len(f));
            f.swap(g);
        }
        return z * g[0].pow(len(f) - 1);
    }
    // Interpolate at the first k elements of an additive sequence.
    struct Nodes {
        P x, iv;
        Nodes(int k, bool pairs = false) : x(std::bit_ceil(unsigned(k))), iv(x.size()) {
            for (int i = 1; i < len(x); ++i) {
                x[i] = pairs ? F(2 * i).sq() + F(2 * i) : F(i);
                iv[i] = x[i].inv();
            }
        }
        void convert(P &v) const {
            for (int k = 1; k < len(v); ++k)
                for (int i = len(v) - 1; i >= k; --i)
                    v[i] = (v[i] + v[i - 1]) * iv[i ^ (i - k)];
            for (int k = len(v) - 2; k >= 0; --k)
                for (int i = k; i < len(v) - 1; ++i)
                    v[i] += x[k] * v[i + 1];
        }
    };
    static P left(const Biv &p, F y) {
        P f(p[0].size());
        for (int i = int(p.size()) - 1; i >= 0; --i)
            for (int h = 0; h < len(f); ++h)
                f[h] = f[h] * y + p[i][h];
        return f;
    }
    static P right(const Biv &p, F z) {
        P f;
        for (const auto &v : p)
            f.push_back(eval(v, z));
        return f;
    }
    static int pow3(int e) {
        int v = 1;
        while (e-- > 0)
            v *= 3;
        return v;
    }
    // Endpoints y,z of a chain of length e with derivative values
    // a,a^(2^b),...,a^(2^((e-1)b)). Eliminate its middle variable.
    Biv chain(int e, F a) const {
        if (e == 1) {
            Biv p(4, P(4, 1));
            p[3][3] = 0;
            p[0][0] += a;
            return p;
        }
        int h = e / 2;
        auto p = chain(h, a), q = chain(e - h, a.frob((h * j.b) % j.n));
        int k = pow3(e) + 1;
        Nodes nodes(k);
        Biv g(k), r(k, P(k));
        for (int i = 0; i < k; ++i)
            g[i] = right(q, i);
        for (int i = 0; i < k; ++i) {
            auto w = left(p, i);
            for (int t = 0; t < k; ++t)
                r[i][t] = resultant(w, g[t]);
            nodes.convert(r[i]);
        }
        for (int t = 0; t < k; ++t) {
            P v(k);
            for (int i = 0; i < k; ++i)
                v[i] = r[i][t];
            nodes.convert(v);
            for (int i = 0; i < k; ++i)
                r[i][t] = v[i];
        }
        return r;
    }
    // Write f(Y)=A(T)+Y B(T), T=Y^2+Y. Split recursively by the low bit.
    static std::pair<P, P> pair_basis(const P &f) {
        if (len(f) < 2)
            return {f, {}};
        P even, odd;
        for (int i = 0; i < len(f); ++i)
            (i & 1 ? odd : even).push_back(f[i]);
        auto [u, v] = pair_basis(even);
        auto [w, z] = pair_basis(odd);
        auto dilate = [](P x) {
            P y(len(x) * 2);
            for (int i = 0; i < len(x); ++i)
                y[2 * i] = x[i];
            trim(y);
            return y;
        };
        u = dilate(u);
        v = dilate(v);
        w = dilate(w);
        z = dilate(z);
        add(u, v, 1);
        add(u, z, 1);
        add(v, w);
        add(v, z);
        add(v, z, 1);
        return {u, v};
    }
    P close(F a) const {
        int e = j.ell, s = j.s, D = pow3(e) * ((1 << s) + 1);
        if (e <= 5) {
            auto r = chain(e, a);
            P f(D + 1);
            for (int i = 0; i < int(r.size()); ++i)
                for (int h = 0; h < len(r[i]); ++h)
                    f[i + (h << s)] += r[i][h];
            trim(f);
            auto [u, v] = pair_basis(f);
            assert(!len(v));
            return u;
        }
        // For the longest chains interpolate directly in the invariant T.
        int h = e / 2;
        auto p = chain(h, a), q = chain(e - h, a.frob((h * j.b) % j.n));
        P v(D / 2 + 1);
        Nodes nodes(len(v), true);
        for (int i = 0; i < len(v); ++i)
            v[i] = resultant(left(p, 2 * i), right(q, F(2 * i).frob(s)));
        nodes.convert(v);
        trim(v);
        return v;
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
    static P mul(P x, P y) {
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
        auto p = [&](F v) { return (v * v.frob(j.t)).pow(3); };
        return p(x) + p(x + 1);
    }
    bool attempt(F x, F &y) const {
        F a = delta(x);
        if (j.b != j.t)
            a = a.frob(j.b);
        P r = close(a);
        if (len(r) < 2)
            return false;
        assert(!eval(r, x.sq() + x));
        Mod m(std::move(r));
        // H(Y)=(T+1)(T^sigma+1)(1+sum_{i<t}T^(2^i))+T+T^sigma.
        // Intersect the resultant with the shorter original derivative.
        P z = {0, 1}, w = {1};
        for (int i = 0; i < j.t; ++i) {
            add(w, z);
            z = square(z);
            m.reduce(z);
        }
        P u = z;
        add(u, P{1});
        P v = u;
        add(v, u, 1);
        m.reduce(v);
        auto h = mul(v, w);
        m.reduce(h);
        add(h, z);
        add(h, P{delta(x), 1});
        auto g = gcd(m.f, h);
        assert(!eval(g, x.sq() + x));
        if (len(g) <= 2 || len(g) > 4096)
            return false;
        P pow = {0, 1};
        for (int i = 0; i < j.n; ++i) {
            pow = square(pow);
            remainder(pow, g);
        }
        add(pow, P{0, 1});
        std::vector<F> values;
        roots(gcd(g, pow), values);
        for (F t : values) {
            y = 0;
            for (int i = 0; i < (j.n + 1) / 2; ++i)
                y = y.sq().sq() + t;
            if (y.sq() + y == t && x != y && x + 1 != y && delta(x) == delta(y))
                return true;
        }
        return false;
    }
    bool solve() const {
        for (unsigned u = 2; u < 4096; u += 2) {
            if (j.n < 13 && u >= (1U << j.n))
                break;
            F y;
            if (attempt(F(u), y)) {
                std::cout << j.n << ',' << j.t << ',' << j.tail << ',' << F(u).hex() << ','
                          << y.hex() << std::endl;
                return true;
            }
        }
        return false;
    }
};
int main() {
    Job j;
    while (std::cin >> j.n >> j.t >> j.tail >> j.ell >> j.b >> j.s) {
        assert(11 <= j.n && j.n < 192 && (j.n & 1) && j.ell >= 1 && j.ell <= 7);
        assert((j.t == j.b || j.n == j.b + j.t) && j.ell * j.b % j.n == j.s);
        auto t = std::clock();
        bool ok = j.n <= 64    ? Search<1>(j).solve()
                  : j.n <= 128 ? Search<2>(j).solve()
                               : Search<3>(j).solve();
        std::cerr << "n=" << j.n << " t=" << j.t << " time=" << std::fixed << std::setprecision(3)
                  << double(std::clock() - t) / CLOCKS_PER_SEC << "\n";
        if (!ok)
            return 1;
    }
}
