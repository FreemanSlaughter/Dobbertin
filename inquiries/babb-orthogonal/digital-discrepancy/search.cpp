// Sparse binary multipliers modulo 2^n - 1. Build with g++ -O3 -std=c++20.
// No arguments generates masks.csv. Two arguments select n and a decimal unit d.
#include <algorithm>
#include <array>
#include <bit>
#include <boost/multiprecision/cpp_int.hpp>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

using boost::multiprecision::cpp_int;
using U = std::uint64_t;
using Words = std::array<U, 5>;

static const cpp_int one = 1;
static int wt(cpp_int x) {
    int total = 0;
    for (; x > 0; x >>= 64) total += std::popcount(static_cast<U>(x));
    return total;
}
static cpp_int inverse(cpp_int x, const cpp_int& m) {
    cpp_int y = m, u = 1, v = 0;
    while (y) {
        const cpp_int t = x / y;
        x -= t * y; swap(x, y);
        u -= t * v; swap(u, v);
    }
    if (x != 1) return 0;
    return (u + m) % m;
}
static Words limbs(cpp_int x) {
    Words w{};
    for (auto& b : w) { b = static_cast<U>(x); x >>= 64; }
    return w;
}

// Explore the two end-around carries until neither can beat the cutoff.
// When U+V>=2^n, reduce by subtracting 2^n and adding one at the bottom.
// U+V=2^n-1 is impossible for a nonempty proper mask and a unit d.
static int sum_weight(const Words& u, const Words& v, int n, int cutoff) {
    U c = 0;
    int weight = 0, trailing = 0;
    bool all_ones = true;
    for (int b = 0; b < n; b += 64) {
        const U x = u[b / 64], y = v[b / 64];
        const U z = x + y + c;
        c = (z < x || (z == x && c));
        const int width = std::min(64, n - b);
        const U word = width == 64 ? z : z & ((U(1) << width) - 1);
        if (width < 64) c = z >> width;
        weight += std::popcount(word);
        if (all_ones) {
            const int run = std::countr_one(word);
            trailing += run;
            all_ones = run == width;
        }
        // The low prefix can only be the plain sum or that sum plus one.
        if (std::min(weight, weight - trailing + int(!all_ones)) >= cutoff)
            return cutoff;
    }
    return c ? weight - trailing + 1 : weight;
}

struct Record {
    cpp_int j = 0, e = 0;
    int score = std::numeric_limits<int>::max();
};

static Record search(int n, const cpp_int& d, const cpp_int& inv) {
    const cpp_int m = (one << n) - 1;
    Record best;
    for (int side = 0; side < 2; ++side) {
        const cpp_int a = side ? inv : d;
        std::vector<cpp_int> rot(n);
        std::vector<Words> single(n);
        std::vector<std::vector<Words>> pair(n, std::vector<Words>(n));
        for (int i = 0; i < n; ++i) {
            rot[i] = m - ((a << i) % m);
            single[i] = limbs(rot[i]);
            for (int h = 0; h < i; ++h)
                pair[h][i] = limbs((rot[h] + rot[i]) % m);
        }
        auto save = [&](const cpp_int& mask, int score) {
            if (score >= best.score) return;
            const cpp_int other = m - ((a * mask) % m);
            if (wt(mask) + wt(other) != score) throw std::logic_error("carry");
            best = side ? Record{other, mask, score} : Record{mask, other, score};
        };
        save(1, 1 + wt(rot[0]));
        // Rotate a least circular gap to be the first, starting at zero.
        for (int i = 1; 2 * i <= n; ++i) {
            const cpp_int left = one + (one << i);
            save(left, 2 + wt((rot[0] + rot[i]) % m));
            for (int p = 2 * i; p <= n - i; ++p) {
                int score = 3 + sum_weight(pair[0][i], single[p], n, best.score - 3);
                if (score < best.score) save(left + (one << p), score);
                for (int r = p + i; r <= n - i; ++r) {
                    score = 4 + sum_weight(pair[0][i], pair[p][r], n, best.score - 4);
                    if (score < best.score) save(left + (one << p) + (one << r), score);
                }
            }
        }
    }
    return best;
}

// Fixed SplitMix64 stream, little-endian words. This picks inputs only.
static U draw(U& state) {
    U z = (state += 0x9e3779b97f4a7c15ULL);
    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
    return z ^ (z >> 31);
}
static cpp_int sample(int n) {
    const cpp_int m = (one << n) - 1;
    U state = 0x5a17ec4b00000000ULL + n;
    auto accept = [&](const cpp_int& x) {
        const int w = wt(x);
        const int r = wt(x ^ ((x << 1) % m)) / 2;
        return 8*w >= 3*n && 2*w <= n && 6*r >= n && 3*r <= n;
    };
    for (;;) {
        cpp_int d = 0;
        for (int b = 0; b < n; b += 64) d += cpp_int(draw(state)) << b;
        d &= m;
        if (accept(d) && accept(inverse(d, m))) return d;
    }
}
static void emit(int n, const cpp_int& d) {
    if (n < 5 || n > 257) throw std::invalid_argument("n outside [5,257]");
    const cpp_int m = (one << n) - 1;
    if (d < 1 || d >= m) throw std::invalid_argument("d outside [1,M)");
    const cpp_int inv = inverse(d, m);
    if (!inv) throw std::invalid_argument("d is not a unit");
    const auto b = search(n, d, inv);
    std::cout << n << ',' << d << ',' << b.j << ',' << b.e << ','
              << wt(b.j) << ',' << wt(b.e) << ',' << b.score << '\n';
}
int main(int argc, char** argv) {
    try {
        std::cout << "n,d,j,e,wt_j,wt_e,score\n";
        if (argc == 1) {
            for (int n = 31; n <= 257; ++n) emit(n, sample(n));
        } else if (argc == 3) {
            const std::string ns(argv[1]), ds(argv[2]);
            const auto decimal = [](const std::string& s) {
                return !s.empty() && s.find_first_not_of("0123456789") == std::string::npos;
            };
            if (!decimal(ns) || !decimal(ds)) throw std::invalid_argument("expected decimal n d");
            cpp_int d = 0;
            for (const char ch : ds) d = 10*d + (ch-'0');
            emit(std::stoi(ns), d);
        } else throw std::invalid_argument("usage: search [n d]");
    } catch (const std::exception& exc) {
        std::cerr << exc.what() << '\n';
        return 1;
    }
}
