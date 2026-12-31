// Optional search. Based on the rotation-invariant correlation from
// report-II/quartic/engine.hpp. The verifier only needs the final collisions.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <omp.h>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
inline Wide product(U a, U b) {
    return (Wide)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a), _mm_cvtsi64_si128(b), 0);
}
inline U reverse(U x) {
    x = __builtin_bswap64(x);
    x = ((x & 0x5555555555555555ULL) << 1) | ((x >> 1) & 0x5555555555555555ULL);
    x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
    return ((x & 0x0f0f0f0f0f0f0f0fULL) << 4) | ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL);
}
struct Map {
    U tab[7][256];
    void init(const U *cols) {
        for (int i = 0; i < 7; i++) {
            tab[i][0] = 0;
            for (unsigned j = 1; j < 256; j++)
                tab[i][j] = tab[i][j & (j - 1)] ^ cols[8 * i + std::countr_zero(j)];
        }
    }
    U operator()(U x) const {
        return tab[0][x & 255] ^ tab[1][(x >> 8) & 255] ^ tab[2][(x >> 16) & 255] ^
               tab[3][(x >> 24) & 255] ^ tab[4][(x >> 32) & 255] ^ tab[5][(x >> 40) & 255] ^
               tab[6][x >> 48];
    }
};
struct Support {
    int a, b, c, m = 0;
    U x = 0, y = 0;
};
struct Field {
    int n;
    U p, mask;
    Map frob[56], coords;
    U reduce(Wide t) const {
        while (t >> n)
            t = product(U(t >> n), p) ^ U(t & mask);
        return U(t);
    }
    U sq(U x) const { return reduce(product(x, x)); }
    Field(int n, U p) : n(n), p(p), mask((U(1) << n) - 1) {
        assert(n >= 2 && n <= 55 && p < 256);
        U F[56][56] = {};
        for (int k = 0; k < n; k++) {
            U z = U(1) << k;
            for (int i = 0; i < n; i++) {
                F[i][k] = z;
                z = sq(z);
            }
            assert(z == (U(1) << k));
        }
        for (int i = 0; i < n; i++)
            frob[i].init(F[i]);
        if (n <= 25)
            return;
        for (U trial = 1;; trial++) {
            U h = (trial * 0x9e3779b97f4a7c15ULL) & mask;
            U A[56] = {}, span[56] = {};
            int rank = 0;
            for (int k = 0; k < n; k++) {
                for (int i = 0; i < n; i++)
                    A[k] |= U(std::popcount(h & F[i][k]) & 1) << i;
                U z = A[k];
                while (z) {
                    U &s = span[std::countr_zero(z)];
                    if (!s) {
                        s = z;
                        rank++;
                        break;
                    }
                    z ^= s;
                }
            }
            if (rank == n) {
                coords.init(A);
                break;
            }
        }
    }
    U key(U z) const {
        U a = coords(z);
        U b = a & ((a << 1) | (a >> (n - 1)));
        Wide t = product(a, reverse(b) >> (64 - n));
        U c = U(t & mask) ^ U(t >> n);
        c ^= c >> 21;
        c *= 0x9e3779b97f4a7c15ULL;
        return c ^ (c >> 33);
    }
    U delta(const Support &s, U x) const {
        U u = frob[s.a % n](x), v = frob[s.b % n](x), w = frob[s.c % n](x);
        U a = reduce(product(x, u)), b = reduce(product(v, w));
        return reduce(product(a, b) ^ product(a ^ x ^ u ^ 1, b ^ v ^ w ^ 1));
    }
    bool search(Support &s, std::vector<U> &table, int bits) const {
        U nslots = U(1) << bits;
        table.assign(nslots, 0);
        if (n <= 25) {
            // Small subfields and base cases. Stop only on a true equality.
            for (U x = 0; x < mask; x += 2) {
                U d = delta(s, x), v = (d * 0x9e3779b97f4a7c15ULL) >> (64 - bits);
                while (table[v]) {
                    U y = table[v] - 1;
                    if (delta(s, y) == d) {
                        s.m = n;
                        s.x = x;
                        s.y = y;
                        return true;
                    }
                    v = (v + 1) & (nslots - 1);
                }
                table[v] = x + 1;
            }
            return false;
        }
        // A random-looking deterministic affine slice. Enumerate it by Gray
        // code, so each Frobenius power needs only a single XOR per step.
        struct Four {
            U x, u, v, w;
        };
        auto init = [&](U x) { return Four{x, frob[s.a](x), frob[s.b](x), frob[s.c](x)}; };
        Four basis[32];
        int cap = std::min(n - 2, 31);
        for (int i = 0; i < cap; i++)
            basis[i] = init(U(2) << i);
        U bias = U(1) << (n - 1);
        Four p = init(bias);
        for (U i = 1; i < (U(1) << cap); ++i) {
            const auto &step = basis[std::countr_zero(i)];
            p.x ^= step.x;
            p.u ^= step.u;
            p.v ^= step.v;
            p.w ^= step.w;
            U a = reduce(product(p.x, p.u)), b = reduce(product(p.v, p.w));
            U d = reduce(product(a, b) ^ product(a ^ p.x ^ p.u ^ 1, b ^ p.v ^ p.w ^ 1));
            U h = key(d);
            U &t = table[h & (nslots - 1)], old = t;
            t = (h & ~U(0xffffffff)) | (p.x ^ bias);
            if (old && ((old ^ h) >> 32) == 0) {
                U y = bias ^ (old & 0xffffffff), z = delta(s, y);
                for (int r = 0; r < n; r++) {
                    if (z == d && (p.x ^ y) > 1) {
                        s.x = p.x;
                        s.y = y;
                        s.m = n;
                        assert(delta(s, s.y) == delta(s, s.x));
                        return true;
                    }
                    z = sq(z);
                    y = sq(y);
                }
            }
        }
        return false;
    }
};

int main() {
    // Low parts of irreducible binary polynomials, verified independently.
    static constexpr U tails[] = {
        0, 0, 3, 3, 3, 5, 3, 3, 27, 3, 9, 5, 9, 27, 33, 3,
        43, 9, 9, 39, 9, 5, 3, 33, 27, 9, 27, 39, 3, 5, 3, 9,
        141, 75, 27, 5, 53, 63, 99, 17, 57, 9, 39, 89, 33, 27, 3, 33,
        45, 113, 29, 75, 9, 71, 125, 71};
    int n;
    puts("n,a,b,c,m,tail,x,y");
    while (std::scanf("%d", &n) == 1) {
        assert(14 <= n && n <= 55);
        std::vector<Support> tasks;
        U M = (U(1) << n) - 1;
        for (int i = 1; i < n; i++)
            for (int j = i + 1; j < n; j++)
                for (int k = j + 1; k < n; k++) {
                    U d = 1 + (U(1) << i) + (U(1) << j) + (U(1) << k);
                    auto rot = [&](int t) { return ((d >> t) | (d << (n - t))) & M; };
                    if (d > rot(i) || d > rot(j) || d > rot(k) || (d == 57 && n % 3))
                        continue;
                    tasks.push_back({i, j, k});
                }
        double begin = omp_get_wtime();
        for (int m = 2; m <= n; m++)
            if (n % m == 0 && (m == n || m <= 17)) {
                Field field(m, tails[m]);
                int bits = m <= 25 ? m : std::min(24, (m + 1) / 2);
#pragma omp parallel
                {
                    std::vector<U> table;
#pragma omp for schedule(dynamic)
                    for (unsigned i = 0; i < tasks.size(); i++)
                        if (!tasks[i].m)
                            field.search(tasks[i], table, bits);
                }
            }
        for (auto s : tasks) {
            assert(s.m);
            std::printf("%d,%d,%d,%d,%d,%lu,%lu,%lu\n", n, s.a, s.b, s.c, s.m, tails[s.m], s.x,
                        s.y);
        }
        std::fflush(stdout);
        std::fprintf(stderr, "n=%d tested=%zu time=%.1fs\n", n, tasks.size(),
                     omp_get_wtime() - begin);
    }
}
