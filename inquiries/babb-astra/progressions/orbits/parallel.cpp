// Optional direct certificates for four-term progressions.
// Adapted from the Babb/Gemini quartic-progressions-extra/search.cpp
// segment method and polynomial arithmetic, and the adjacent search.cpp.
// Deterministic blocks, a fixed endpoint cache and a different orbit map.
// Build with g++ -O3 -std=c++20 -march=native -fopenmp parallel.cpp -o build/parallel
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <charconv>
#include <cstdint>
#include <immintrin.h>
#include <iostream>
#include <omp.h>
#include <string>
#include <string_view>
#include <vector>

#ifdef NDEBUG
#error This generator requires assertions.
#endif

namespace {
using U = std::uint64_t;
using W = __uint128_t;

std::string hexadecimal(W x) {
    std::string s;
    do {
        s.push_back("0123456789abcdef"[x & 15]);
        x >>= 4;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}

inline W small_product(U x, U y) {
    return W(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0));
}

struct Polynomial {
    W lo;
    U hi;
    Polynomial operator^(Polynomial r) const { return {lo ^ r.lo, hi ^ r.hi}; }
};

template<int n>
inline Polynomial product(W a, W b) {
    if constexpr (n <= 64)
        return {small_product(a, b), 0};
    const __m128i x = (__m128i)a, y = (__m128i)b;
    const W ll = W(_mm_clmulepi64_si128(x, y, 0));
    const W cross = W(_mm_xor_si128(_mm_clmulepi64_si128(x, y, 1),
                                    _mm_clmulepi64_si128(x, y, 16)));
    const W hh = W(_mm_clmulepi64_si128(x, y, 17));
    return {ll ^ (cross << 64), U(cross >> 64) ^ U(hh)};
}

inline W reflect(W x) {
    const __m128i table = _mm_setr_epi8(0,8,4,12,2,10,6,14,1,9,5,13,3,11,7,15);
    const __m128i mask = _mm_set1_epi8(15);
    const __m128i hi = _mm_shuffle_epi8(table, _mm_and_si128((__m128i)x, mask));
    const __m128i lo = _mm_shuffle_epi8(table, _mm_and_si128(_mm_srli_epi16((__m128i)x, 4), mask));
    return W(_mm_shuffle_epi8(_mm_or_si128(_mm_slli_epi16(hi, 4), lo),
                              _mm_setr_epi8(15,14,13,12,11,10,9,8,7,6,5,4,3,2,1,0)));
}

inline U mix(U x) {
    x ^= x >> 30;
    x *= 0xbf58476d1ce4e5b9ULL;
    x ^= x >> 27;
    x *= 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Each stream owns its input state, queue of segment endpoints and identifiers.
constexpr unsigned lanes = 8, streams = 32;
struct Segment {
    W end;
    U id, length;
};
struct alignas(64) Stream {
    W x[lanes];
    U id[lanes], length[lanes];
    std::vector<Segment> done;
};

template<int n, U tail>
class Progression {
    static_assert(n >= 31 && n <= 89 && tail < 256);
    static constexpr W mask = (W(1) << n) - 1;
    static constexpr int bytes = (n + 7) / 8;
    static constexpr int stopbits = n < 50 ? 7 : n < 67 ? 13 : n < 76 ? 16 : 18;
    static constexpr U stopmask = (U(1) << stopbits) - 1;
    static constexpr U cutoff = U(16) << stopbits;
    struct Conjugates { W a, b, c; };
    alignas(64) Conjugates rotations[bytes][256]{};
    alignas(64) W coordinates[bytes][256]{};
    const int t;
    const U seed;

    static W reduce(Polynomial p) {
        // n <= 89 and deg(tail) <= 7, so two folds suffice.
        W h = (p.lo >> n) ^ (W(p.hi) << (128 - n));
        W v = (p.lo & mask) ^ small_product(U(h), tail);
        if constexpr (n > 64) v ^= small_product(U(h >> 64), tail) << 64;
        return (v & mask) ^ small_product(U(v >> n), tail);
    }

    static W square(W x) {
        return reduce({small_product(U(x), U(x)), U(small_product(U(x >> 64), U(x >> 64)))});
    }

    // Independent field arithmetic for checking a reported row.
    static W multiply_slow(W x, W y) {
        W z = 0;
        while (y) {
            if (y & 1) z ^= x;
            x <<= 1;
            y >>= 1;
            if (x >> n) x ^= (W(1) << n) | tail;
        }
        return z;
    }

    W slow_power(W x) const {
        W y = x;
        for (int j = 1; j <= 3; ++j) {
            for (int k = 0; k < t; ++k) x = multiply_slow(x, x);
            y = multiply_slow(y, x);
        }
        return y;
    }

    W slow_derivative(W x) const { return slow_power(x) ^ slow_power(x ^ 1); }

    W start(U id) const {
        U low = mix(id + seed);
        U high = mix(id + seed + 0x9e3779b97f4a7c15ULL);
        return ((W(high) << 64) | low) & mask;
    }

    inline W derivative(W x) const {
        W a = 0, b = 0, c = 0;
#pragma GCC unroll 12
        for (int j = 0; j < bytes; ++j) {
            const auto r = rotations[j][(x >> (j * 8)) & 255];
            a ^= r.a;
            b ^= r.b;
            c ^= r.c;
        }
        // Shift all other slots by x. The derivative is the product
        // of the three shifted slots plus (x^2+x) times the slot sum.
        W p = reduce(product<n>(x ^ a ^ 1, x ^ b ^ 1));
        return reduce(product<n>(p, x ^ c ^ 1) ^ product<n>(square(x) ^ x, x ^ a ^ b ^ c));
    }

    inline W orbit(W x) const {
        W a = 0;
#pragma GCC unroll 12
        for (int j = 0; j < bytes; ++j)
            a ^= coordinates[j][(x >> (j * 8)) & 255];
        // The lag-three mask rotates along with a. Reverse the n bits,
        // then multiply modulo Z^n+1 to make an orbit invariant.
        W b = a & (((a << 3) & mask) | (a >> (n - 3)));
        auto p = product<n>(a, reflect(b) >> (128 - n));
        W h = (p.lo & mask) ^ (p.lo >> n) ^ (W(p.hi) << (128 - n));
        h ^= seed;
        h ^= h >> 23;
        h *= 0xd1342543de82ef95ULL;
        h ^= h >> 39;
        return h & mask;
    }

    inline W step(W x) const { return orbit(derivative(x)); }

public:
    Progression(int shift, U salt) : t(shift), seed(salt) {
        // n is a listed prime. Exclude both linear factors of the modulus.
        static_assert((tail & 1) && std::popcount(tail) % 2 == 0);
        W z = 2;
        for (int i = 0; i < n; ++i) z = multiply_slow(z, z);
        assert(z == 2);
        W F[n][bytes * 8]{}, cols[bytes * 8]{};
        for (int j = 0; j < n; ++j) {
            W x = W(1) << j;
            for (int k = 0; k < n; ++k) {
                F[k][j] = x;
                x = square(x);
            }
            assert(x == (W(1) << j));
        }
        for (U m = 1; ; ++m) {
            assert(m <= 4096);
            W functional = mix(m), rows[n]{};
            int rank = 0;
            for (int j = 0; j < n; ++j) {
                W v = 0;
                for (int k = 0; k < n; ++k)
                    v |= W(std::popcount(U(functional & F[k][j])) & 1) << k;
                cols[j] = v;
                while (v) {
                    int bit = U(v) ? std::countr_zero(U(v)) : 64 + std::countr_zero(U(v >> 64));
                    if (!rows[bit]) { rows[bit] = v; ++rank; break; }
                    v ^= rows[bit];
                }
            }
            if (rank == n) break;
        }
        for (int j = 0; j < bytes; ++j)
            for (unsigned x = 1; x < 256; ++x) {
                int i = 8 * j + std::countr_zero(x);
                unsigned rest = x & (x - 1);
                auto r = rotations[j][rest];
                rotations[j][x] = {r.a ^ F[t][i], r.b ^ F[2*t % n][i], r.c ^ F[3*t % n][i]};
                coordinates[j][x] = coordinates[j][rest] ^ cols[i];
            }
        for (int i = 0; i < 32; ++i) {
            W x = start(i);
            assert(square(x) == multiply_slow(x, x));
            assert(derivative(x) == slow_derivative(x));
            assert(orbit(x) == orbit(square(x)));
            assert(step(x) == step(square(x) ^ 1));
        }
    }

    bool match(Segment a, Segment b) const {
        if (a.length < b.length) std::swap(a, b);
        W x = start(a.id), y = start(b.id);
        for (U i = b.length; i < a.length; ++i) x = step(x);
        if (x == y) return false; // Shared suffix, no distinct predecessors here.
        for (U i = 0; i < b.length; ++i) {
            W u = step(x), v = step(y);
            if (u == v) {
                W dx = derivative(x), dy = derivative(y);
                for (int k = 0; k < n; ++k) {
                    if (dx == dy && (x ^ y) > 1) {
                        assert(slow_derivative(x) == slow_derivative(y));
                        std::cout << n << ',' << t << ',' << tail << ','
                                  << hexadecimal(x) << ',' << hexadecimal(y) << std::endl;
                        std::cerr << "segments=" << a.id << "/" << a.length
                                  << ',' << b.id << "/" << b.length << " rotation=" << k << '\n';
                        return true;
                    }
                    y = square(y);
                    dy = square(dy);
                }
                return false; // A repeated derivative orbit can also be trivial.
            }
            x = u;
            y = v;
        }
        std::abort(); // Segment endpoints were equal.
    }

    void advance(Stream& s, U rounds) const {
        s.done.clear();
        for (U i = 0; i < rounds; ++i) {
#pragma GCC unroll 4
            for (unsigned j = 0; j < lanes; ++j) s.x[j] = step(s.x[j]);
            for (unsigned j = 0; j < lanes; ++j) {
                ++s.length[j];
                if ((U(s.x[j]) & stopmask) == 0)
                    s.done.push_back({s.x[j], s.id[j], s.length[j]});
                else if (s.length[j] < cutoff)
                    continue;
                s.id[j] += lanes * streams;
                s.x[j] = start(s.id[j]);
                s.length[j] = 0;
            }
        }
    }

    bool run(unsigned bits) const {
        constexpr U slots = n < 50 ? 1ULL << 14 : 1ULL << 20;
        constexpr U block = U(1) << (n < 50 ? 12 : 22);
        const U limit = U(1) << bits;
        std::vector<Segment> cache(slots);
        std::array<Stream, streams> state{};
        for (unsigned i = 0; i < streams; ++i)
            for (unsigned j = 0; j < lanes; ++j) {
                state[i].id[j] = lanes * i + j + 1;
                state[i].x[j] = start(state[i].id[j]);
            }
        U joins = 0, stored = 0, resets = 0;
        const double begin = omp_get_wtime();
        auto report = [&](U done) {
            double seconds = omp_get_wtime() - begin;
            std::cerr << "n=" << n << " t=" << t << " steps=" << done
                      << " joins=" << joins << " stored=" << stored << " resets=" << resets
                      << " seconds=" << seconds << " Msteps/s=" << done / seconds / 1e6 << '\n';
        };
        for (U done = 0; done < limit; ) {
            const U count = std::min(block, limit - done);
#pragma omp parallel for schedule(dynamic,1)
            for (unsigned i = 0; i < streams; ++i) advance(state[i], count / (lanes * streams));
            done += count;
            // Fixed merge order even with heterogeneous cores and varying thread counts.
            for (const auto& s : state) for (auto event : s.done) {
                if (stored == slots * 3 / 4) {
                    std::fill(cache.begin(), cache.end(), Segment{});
                    ++resets;
                    stored = 0;
                }
                U slot = mix(U(event.end >> stopbits) ^ U(event.end >> 64)) & (slots - 1);
                while (cache[slot].id && cache[slot].end != event.end)
                    slot = (slot + 1) & (slots - 1);
                if (cache[slot].id) {
                    ++joins;
                    if (match(cache[slot], event)) {
                        report(done);
                        return true;
                    }
                } else ++stored;
                cache[slot] = event;
            }
            if (done == limit || !(done & ((U(1) << 29) - 1))) report(done);
        }
        return false;
    }
};

bool integer(std::string_view text, U& x) {
    const char* end = text.data() + text.size();
    auto [pos, ec] = std::from_chars(text.data(), end, x);
    return pos == end && ec == std::errc{};
}
} // namespace

int main(int argc, char** argv) {
    U n = 0, t = 0, bits = 0, salt = 0;
    if ((argc != 4 && argc != 5) || !integer(argv[1], n) || !integer(argv[2], t) ||
        !integer(argv[3], bits) || (argc == 5 && !integer(argv[4], salt)) ||
        t < 1 || t > n/2 || bits < 8 || bits > 40) {
        std::cerr << "usage: parallel n t log2_steps [seed]\n";
        return 2;
    }
    omp_set_num_threads(std::min(int(streams), omp_get_max_threads()));
    switch (n) {
    case 31: return !Progression<31, 9>(t, salt).run(bits);
    case 43: return !Progression<43, 89>(t, salt).run(bits);
    case 61: return !Progression<61, 39>(t, salt).run(bits);
    case 67: return !Progression<67, 39>(t, salt).run(bits);
    case 71: return !Progression<71, 43>(t, salt).run(bits);
    case 73: return !Progression<73, 29>(t, salt).run(bits);
    case 79: return !Progression<79, 29>(t, salt).run(bits);
    case 83: return !Progression<83, 149>(t, salt).run(bits);
    case 89: return !Progression<89, 105>(t, salt).run(bits);
    default:
        std::cerr << "supported dimensions: 31 43 61 67 71 73 79 83 89\n";
        return 2;
    }
}
