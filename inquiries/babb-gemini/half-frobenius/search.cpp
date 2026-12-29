// Collision search for X^(m+2^((n+sign)/2)), sign in {+1,-1}.
// The minus version gives 1+mT after an output Frobenius rotation.
// Generalized from the field arithmetic and elimination in templates/find13.cpp.
// Input per row (decimal): m n tail sign, where the modulus is T^n+tail.
// Output m,n,tail,x,y. Missing outputs are NOT a test for APN.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <immintrin.h>
#include <iostream>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using E = __uint128_t;
using Poly = std::vector<E>; // ascending powers

inline E clmul(u64 x, u64 y) {
    return (E)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0);
}

std::string decimal(E x) {
    std::string s;
    do {
        s += char('0' + x % 10);
        x /= 10;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}

struct Search {
    int m, n, r, sign;
    u64 tail;
    E mask;
    Search(int m, int n, u64 tail, int sign)
        : m(m), n(n), r((n + sign) / 2), sign(sign), tail(tail), mask((E(1) << n) - 1) {}

    inline E mul(E x, E y) const {
        E lo = clmul(x, y);
        if (n <= 64) {
            while (lo >> n)
                lo = (lo & mask) ^ clmul(lo >> n, tail);
            return lo;
        }
        E cross = clmul(x, y >> 64) ^ clmul(x >> 64, y);
        lo ^= cross << 64;
        E hi = clmul(x >> 64, y >> 64) ^ (cross >> 64);
        for (;;) {
            // Fold the quotient by T^n back into the two low limbs.
            E q = (lo >> n) ^ (hi << (128 - n));
            if (!q)
                return lo;
            E t = clmul(q >> 64, tail);
            lo = (lo & mask) ^ clmul(q, tail) ^ (t << 64);
            hi = t >> 64;
        }
    }

    E fr(E x, int k) const {
        while (k--)
            x = mul(x, x);
        return x;
    }
    E inverse(E x) const {
        assert(x);
        E z = x;
        for (int i = 1; i < n - 1; i++)
            z = mul(mul(z, z), x);
        z = mul(z, z);
        assert(mul(x, z) == 1);
        return z;
    }
    E power(E x) const {
        E z = fr(x, r);
        for (int j = m; j; j >>= 1) {
            if (j & 1)
                z = mul(z, x);
            x = mul(x, x);
        }
        return z;
    }
    E delta(E x) const { return power(x) ^ power(x ^ 1); }

    static void trim(Poly &a) {
        while (!a.empty() && !a.back())
            a.pop_back();
    }
    static void add(Poly &a, const Poly &b, int shift = 0) {
        if (a.size() < b.size() + shift)
            a.resize(b.size() + shift);
        for (int i = 0; i < int(b.size()); i++)
            a[i + shift] ^= b[i];
        trim(a);
    }
    void scale(Poly &a, E c) const {
        for (auto &x : a)
            x = mul(x, c);
        trim(a);
    }
    void monic(Poly &a) const {
        if (!a.empty() && a.back() != 1)
            scale(a, inverse(a.back()));
    }
    Poly product(const Poly &a, const Poly &b) const {
        Poly z(a.size() + b.size());
        for (int i = 0; i < int(a.size()); i++)
            if (a[i])
                for (int j = 0; j < int(b.size()); j++)
                    if (b[j])
                        z[i + j] ^= mul(a[i], b[j]);
        trim(z);
        return z;
    }
    Poly square(const Poly &a) const {
        Poly z(a.size() * 2);
        for (int i = 0; i < int(a.size()); i++)
            z[i * 2] = mul(a[i], a[i]);
        trim(z);
        return z;
    }
    Poly power(Poly a) const {
        Poly z = {1};
        for (int j = m; j; j >>= 1) {
            if (j & 1)
                z = product(z, a);
            if (j > 1)
                a = square(a);
        }
        return z;
    }
    void reduce(Poly &a, const Poly &b) const {
        assert(!b.empty() && b.back() == 1);
        int d = int(b.size()) - 1;
        while (int(a.size()) > d) {
            E c = a.back();
            a.pop_back();
            if (c) {
                E *p = a.data() + a.size() - d;
                for (int j = 0; j < d; j++)
                    if (b[j])
                        p[j] ^= mul(b[j], c);
            }
        }
        trim(a);
    }
    Poly gcd(Poly a, Poly b) const {
        while (!b.empty()) {
            monic(b);
            reduce(a, b);
            a.swap(b);
        }
        monic(a);
        return a;
    }
    static void divide_linear(Poly &a, E x, const Search &s) {
        E v = 0;
        for (int j = int(a.size()) - 1; j >= 0; j--) {
            E u = a[j] ^ s.mul(v, x);
            a[j] = v;
            v = u;
        }
        assert(!v);
        trim(a);
    }
    bool attempt(E x, E &y) const {
        E a = delta(x), b = fr(a, r);
        // h=(Y+1)^m+Y^m, L=a+Y^m, N=L+h, so Y^(2^r)=N/h.
        Poly h(m), L(m + 1);
        for (int j = 0; j < m; ++j)
            if ((j & m) == j)
                h[j] = 1;
        L[0] = a;
        L[m] = 1;
        Poly N = L;
        add(N, h);
        Poly phi = power(L), t = power(N), bh = power(h);
        add(t, phi);
        // The closing Frobenius is Y^2 or sqrt(Y), respectively.
        if (sign < 0) {
            phi = square(phi);
            t = square(t);
            bh = square(bh);
            b = mul(b, b);
        }
        add(phi, t, sign > 0 ? 2 : 1);
        scale(bh, b);
        add(phi, bh);
        assert(int(phi.size()) == (sign > 0 ? m * m + 2 : 2 * m * m + 1) && phi.back() == 1);
        Poly f = {0, 1};
        for (int i = 0; i < r; i++) {
            f = square(f);
            reduce(f, phi);
        }
        f = product(f, h);
        add(f, N);
        auto d = gcd(phi, f);
        if (d.size() != 5)
            return false;
        divide_linear(d, x, *this);
        divide_linear(d, x ^ 1, *this);
        // Select a quadratic residual factor with roots y and y+1.
        if (d.size() != 3 || d[1] != 1)
            return false;
        y = 0;
        for (int j = 0; j <= (n - 1) / 2; j++)
            y = fr(y, 2) ^ d[0];
        return y != x && (y ^ 1) != x && delta(y) == a;
    }
};

int main() {
    int m, n, sign;
    u64 tail;
    while (std::cin >> m >> n >> tail >> sign) {
        assert(n >= 3 && n < 128 && (n & 1));
        assert(m > 1 && (m & 1) && m <= 31 && (sign == 1 || sign == -1));
        assert(tail && E(tail) < (E(1) << n));
        Search s(m, n, tail, sign);
        E y = 0, x = 0;
        // On small fields use a direct scan, including the pair {0,1}.
        if (n <= 19) {
            std::vector<int> seen(1u << n, -1);
            for (unsigned i = 0; i < (1u << n); i += 2) {
                unsigned v = s.delta(i);
                if (seen[v] >= 0) {
                    x = seen[v];
                    y = i;
                    break;
                }
                seen[v] = i;
            }
        } else {
            for (unsigned i = 2; i <= 512; i += 2) {
                E candidate;
                if (s.attempt(i, candidate)) {
                    x = i;
                    y = candidate;
                    break;
                }
            }
        }
        if ((x ^ y) > 1 && s.delta(x) == s.delta(y)) {
            std::cout << m << ',' << n << ',' << tail << ',' << decimal(x) << ',' << decimal(y)
                      << std::endl;
        } else {
            std::cerr << "No witness: " << m << " " << n << " " << sign << '\n';
        }
    }
}
