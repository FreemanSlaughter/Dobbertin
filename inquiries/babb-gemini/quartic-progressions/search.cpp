// Direct witnesses for f_t(X)=X F^t(X) F^{2t}(X) F^{3t}(X).
// Adapted from the orbit comparison in report-II/quartic/engine.hpp.
// Input n t tail. Output n,t,tail,x,y with hexadecimal field elements.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <immintrin.h>
#include <iostream>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
inline Wide product(U x, U y) {
    return Wide(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0));
}
inline U reverse_bits(U x) {
    x = __builtin_bswap64(x);
    x = ((x & 0x5555555555555555ULL) << 1) | ((x >> 1) & 0x5555555555555555ULL);
    x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
    return ((x & 0x0f0f0f0f0f0f0f0fULL) << 4) | ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL);
}
struct Linear {
    U table[8][256];
    void setup(const U *columns) {
        for (int i = 0; i < 8; i++) {
            table[i][0] = 0;
            for (int j = 1; j < 256; j++)
                table[i][j] =
                    table[i][j & (j - 1)] ^ columns[8 * i + std::countr_zero(unsigned(j))];
        }
    }
    U low(U x) const {
        return table[0][x & 255] ^ table[1][(x >> 8) & 255] ^ table[2][(x >> 16) & 255] ^
               table[3][(x >> 24) & 255];
    }
    U high(U x) const {
        return table[4][(x >> 32) & 255] ^ table[5][(x >> 40) & 255] ^
               table[6][(x >> 48) & 255] ^ table[7][x >> 56];
    }
    U eval(U x) const { return low(x) ^ high(x); }
};
struct Field {
    int n;
    U tail, mask;
    Linear maps[64], coord;
    U reduce(Wide x) const {
        Wide a = product(U(x >> n), tail) ^ (U(x) & mask);
        return U(product(U(a >> n), tail)) ^ (U(a) & mask);
    }
    U sq(U x) const { return reduce(product(x, x)); }
    explicit Field(int n, U p) : n(n), tail(p), mask((U(1) << n) - 1) {
        assert(n >= 8 && n <= 63 && 2 * int(std::bit_width(p)) < n + 2);
        U F[64][64] = {};
        for (int j = 0; j < n; j++) {
            U x = U(1) << j;
            for (int k = 0; k < n; k++) {
                F[k][j] = x;
                x = sq(x);
            }
            assert(x == (U(1) << j));
        }
        for (int k = 0; k < n; k++)
            maps[k].setup(F[k]);
        // Use a binary functional whose values on the Frobenius orbit
        // give a linear coordinate system, certified by full rank.
        for (U seed = 1;; seed++) {
            U h = (seed * 0x9e3779b97f4a7c15ULL) & mask;
            U basis[64] = {}, cols[64] = {};
            int rank = 0;
            for (int j = 0; j < n; j++) {
                for (int k = 0; k < n; k++)
                    cols[j] |= U(std::popcount(h & F[k][j]) & 1) << k;
                U v = cols[j];
                while (v) {
                    auto &b = basis[std::countr_zero(v)];
                    if (!b) {
                        b = v;
                        rank++;
                        break;
                    }
                    v ^= b;
                }
            }
            if (rank == n) {
                coord.setup(cols);
                break;
            }
        }
    }
    U key(U x) const {
        // Rotation-invariant binary cyclic correlation. False matches
        // only cost extra direct checks and overwritten entries are harmless.
        U a = coord.eval(x);
        U b = a & (((a << 1) & mask) | (a >> (n - 1)));
        Wide v = product(a, reverse_bits(b) >> (64 - n));
        U h = (U(v) & mask) ^ U(v >> n);
        h *= 0x9e3779b97f4a7c15ULL;
        return h ^ (h >> 32);
    }
    bool solve(int t) const {
        auto &a = maps[t], &b = maps[2 * t % n], &c = maps[3 * t % n];
        auto combine = [&](U x, U u, U v, U w) {
            U p = reduce(product(x, u)), q = reduce(product(v, w));
            return reduce(product(p, q) ^ product(p ^ x ^ u ^ 1, q ^ v ^ w ^ 1));
        };
        auto deriv = [&](U x) { return combine(x, a.eval(x), b.eval(x), c.eval(x)); };
        auto output = [&](U x, U y) {
            assert((x ^ y) > 1 && deriv(x) == deriv(y));
            std::cout << n << ',' << t << ',' << tail << ',' << std::hex << x << ',' << y
                      << std::dec << std::endl;
            return true;
        };
        if (n <= 20) {
            std::vector<U> tab(U(1) << n);
            for (U x = 0; x <= mask; x += 2) {
                auto &v = tab[deriv(x)];
                if (v)
                    return output(x, v - 1);
                v = x + 1;
            }
            return false;
        }
        int bits = std::min(27, (n - 3) / 2);
        std::vector<U> table(U(1) << bits);
        for (U epoch = 0; epoch < 32; epoch++) {
            U offset = epoch << 32;
            if (offset > mask)
                break;
            U p = a.high(offset), q = b.high(offset), r = c.high(offset);
            auto trial = [&](U m) {
                U x = offset + 2 * m;
                return combine(x, p ^ a.low(x), q ^ b.low(x), r ^ c.low(x));
            };
            std::fill(table.begin(), table.end(), 0);
            U limit = std::min(U(1) << 31, U(1) << (n - 1));
            // Queue future accesses without changing the trial order.
            constexpr U lookahead = 32;
            U cachedD[lookahead], cachedKey[lookahead];
            for (U m = 1; m < limit + lookahead; m++) {
                U slot = m % lookahead;
                U d = 0, h = 0;
                if (m > lookahead) {
                    d = cachedD[slot];
                    h = cachedKey[slot];
                }
                if (m < limit) {
                    cachedD[slot] = trial(m);
                    cachedKey[slot] = key(cachedD[slot]);
                    __builtin_prefetch(&table[cachedKey[slot] & (table.size() - 1)], 1, 0);
                }
                if (m <= lookahead)
                    continue;
                U index = m - lookahead;
                U &v = table[h & (table.size() - 1)], old = v;
                v = (h & 0xffffffff00000000ULL) | index;
                if (old && ((old ^ h) >> 32) == 0) {
                    U j = U(std::uint32_t(old)), y = offset + 2 * j, z = trial(j);
                    for (int k = 0; k < n; k++) {
                        if (z == d && (y ^ (offset + 2 * index)) > 1)
                            return output(offset + 2 * index, y);
                        y = sq(y);
                        z = sq(z);
                    }
                }
            }
        }
        return false;
    }
};
int main() {
    int n, t;
    U p;
    while (std::cin >> n >> t >> p) {
        auto start = std::clock();
        Field f(n, p);
        if (!f.solve(t))
            return 1;
        std::cerr << "n=" << n << " t=" << t
                  << " cpu=" << double(std::clock() - start) / CLOCKS_PER_SEC << "s\n";
    }
}
