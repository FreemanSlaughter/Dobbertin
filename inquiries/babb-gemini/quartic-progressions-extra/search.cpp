// Direct derivative witnesses for the quartic arithmetic progressions.
// The state is a field element. Following the derivative through
// Frobenius orbits keeps only the first and last inputs of a segment.
// Every reported pair is checked explicitly at the end.
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <unordered_map>

using U = std::uint64_t;
using W = __uint128_t;
struct Polynomial {
  W lo;
  U hi;
};
inline W clmul(U u, U v) {
  return W(_mm_clmulepi64_si128(_mm_cvtsi64_si128(u), _mm_cvtsi64_si128(v), 0));
}
inline Polynomial product(W u, W v) {
  __m128i x = (__m128i)u, y = (__m128i)v;
  W a = W(_mm_clmulepi64_si128(x, y, 0));
  W b = W(_mm_clmulepi64_si128(x, y, 1)) ^ W(_mm_clmulepi64_si128(x, y, 16));
  W c = W(_mm_clmulepi64_si128(x, y, 17));
  return {a ^ (b << 64), U(b >> 64) ^ U(c)};
}
inline Polynomial operator^(Polynomial a, Polynomial b) {
  return {a.lo ^ b.lo, a.hi ^ b.hi};
}
inline U reverse64(U v) {
  v = __builtin_bswap64(v);
  v = ((v & 0x5555555555555555ULL) << 1) | ((v >> 1) & 0x5555555555555555ULL);
  v = ((v & 0x3333333333333333ULL) << 2) | ((v >> 2) & 0x3333333333333333ULL);
  return ((v & 0x0f0f0f0f0f0f0f0fULL) << 4) |
         ((v >> 4) & 0x0f0f0f0f0f0f0f0fULL);
}
struct Segment {
  U first, length, hi;
};
constexpr unsigned lanes = 12;
constexpr U multiplier = 0x9e3779b97f4a7c15ULL;

template <int n, U tail> struct Field {
  static_assert(n > 64 && n <= 96);
  static constexpr W mask = (W(1) << n) - 1;
  static constexpr int bytes = (n + 7) / 8;
  static constexpr unsigned stopbits = 15 + (n - 67) / 4;
  static constexpr U stopmask = (U(1) << stopbits) - 1;
  int t;
  struct Triple {
    W a, b, c;
  };
  alignas(64) Triple rotations[bytes][256];
  alignas(64) W coords[bytes][256];
  static W reduce(Polynomial v) {
    W high = (v.lo >> n) ^ (W(v.hi) << (128 - n));
    W t = (v.lo & mask) ^ clmul(U(high), tail) ^
          (clmul(U(high >> 64), tail) << 64);
    return (t & mask) ^ clmul(U(t >> n), tail);
  }
  static W sq(W x) {
    return reduce({clmul(U(x), U(x)), U(clmul(U(x >> 64), U(x >> 64)))});
  }
  static W start(U id) {
    W x = W(id) * multiplier;
    x ^= x >> 27;
    x *= 0xd6e8feb86659fd93ULL;
    return x & mask;
  }
  explicit Field(int shift) : t(shift) {
    W F[n][bytes * 8] = {};
    for (int j = 0; j < n; j++) {
      W x = W(1) << j;
      for (int k = 0; k < n; k++) {
        F[k][j] = x;
        x = sq(x);
      }
      assert(x == (W(1) << j));
    }
    // The columns give a normal coordinate system. A square rotates
    // its n bits by one place.
    W cols[bytes * 8] = {};
    for (U seed = 1;; seed++) {
      W h = start(seed), basis[n] = {};
      int rank = 0;
      for (int j = 0; j < n; j++) {
        cols[j] = 0;
        for (int k = 0; k < n; k++) {
          W z = h & F[k][j];
          cols[j] |= W(__builtin_parityll(U(z) ^ U(z >> 64))) << k;
        }
        W x = cols[j];
        while (x) {
          int i =
              U(x) ? std::countr_zero(U(x)) : 64 + std::countr_zero(U(x >> 64));
          if (!basis[i]) {
            basis[i] = x;
            rank++;
            break;
          }
          x ^= basis[i];
        }
      }
      if (rank == n)
        break;
    }
    for (int j = 0; j < bytes; j++) {
      rotations[j][0] = {0, 0, 0};
      coords[j][0] = 0;
      for (unsigned i = 1; i < 256; i++) {
        int k = 8 * j + std::countr_zero(i);
        auto [a, b, c] = rotations[j][i & (i - 1)];
        rotations[j][i] = {a ^ F[t][k], b ^ F[(2 * t) % n][k],
                           c ^ F[(3 * t) % n][k]};
        coords[j][i] = cols[k] ^ coords[j][i & (i - 1)];
      }
    }
    for (int i = 1; i <= 128; i++) {
      W x = start(i);
      assert(key(x) == key(sq(x)));
      assert(derivative(sq(x)) == sq(derivative(x)));
    }
  }
  inline W derivative(W x) const {
    W a = 0, b = 0, c = 0;
#pragma GCC unroll 12
    for (int i = 0; i < bytes; i++) {
      auto v = rotations[i][(x >> (8 * i)) & 255];
      a ^= v.a;
      b ^= v.b;
      c ^= v.c;
    }
    W p = reduce(product(x, a)), q = reduce(product(b, c));
    return reduce(product(p, q) ^ product(p ^ x ^ a ^ 1, q ^ b ^ c ^ 1));
  }
  inline W key(W v) const {
    W a = 0;
#pragma GCC unroll 12
    for (int i = 0; i < bytes; i++)
      a ^= coords[i][(v >> (8 * i)) & 255];
    W b = a & (((a << 1) & mask) ^ (a >> (n - 1)));
    W rev = ((W(reverse64(U(b))) << 64) | reverse64(U(b >> 64))) >> (128 - n);
    Polynomial q = product(a, rev);
    W h = (q.lo & mask) ^ (q.lo >> n) ^ (W(q.hi) << (128 - n));
    h ^= h >> 33;
    h *= multiplier;
    h ^= h >> 27;
    return h & mask;
  }
  inline W step(W x) const { return key(derivative(x)); }
  static void hex(W x) {
    if (x >= 16)
      hex(x >> 4);
    std::cout << "0123456789abcdef"[x & 15];
  }
  bool check(W x, W y) const {
    W d = derivative(x), e = derivative(y);
    for (int j = 0; j < n; j++) {
      if (e == d && (x ^ y) > 1) {
        assert(derivative(x) == derivative(y));
        std::cout << n << ',' << t << ',' << tail << ',';
        hex(x);
        std::cout << ',';
        hex(y);
        std::cout << std::endl;
        return true;
      }
      y = sq(y);
      e = sq(e);
    }
    return false;
  }
  bool match(Segment a, Segment b) const {
    if (a.length < b.length)
      std::swap(a, b);
    W x = start(a.first), y = start(b.first);
    for (U j = b.length; j < a.length; j++)
      x = step(x);
    if (x == y)
      return false;
    for (U j = 0; j < b.length; j++) {
      W nx = step(x), ny = step(y);
      if (nx == ny)
        return check(x, y);
      x = nx;
      y = ny;
    }
    std::abort();
  }
  bool solve(U limit) const {
    std::unordered_map<U, Segment> saved;
    U id = 0;
    W x[lanes] = {};
    U ids[lanes], len[lanes] = {};
    for (unsigned j = 0; j < lanes; j++) {
      ids[j] = ++id;
      x[j] = start(id);
    }
    U repeats = 0;
    auto begin = std::chrono::steady_clock::now();
    for (U done = 0; done < limit; done += lanes) {
#pragma GCC unroll 4
      for (unsigned j = 0; j < lanes; j++)
        x[j] = step(x[j]);
      for (unsigned j = 0; j < lanes; j++) {
        len[j]++;
        if (__builtin_expect((U(x[j]) & stopmask) == 0, 0)) {
          Segment current = {ids[j], len[j], U(x[j] >> 64)};
          auto [it, inserted] = saved.emplace(U(x[j]), current);
          if (!inserted && it->second.hi == current.hi) {
            repeats++;
            if (match(it->second, current)) {
              double sec = std::chrono::duration<double>(
                               std::chrono::steady_clock::now() - begin)
                               .count();
              std::cerr << n << " " << t << " trials=" << done + lanes
                        << " seconds=" << sec << " joins=" << repeats
                        << std::endl;
              return true;
            }
          }
        } else if (len[j] < (16ULL << stopbits))
          continue;
        ids[j] = ++id;
        x[j] = start(id);
        len[j] = 0;
      }
    }
    return false;
  }
};

int main(int argc, char **argv) {
  if (argc < 3 || argc > 4)
    return 2;
  int n = std::atoi(argv[1]), t = std::atoi(argv[2]);
  if (t < 1 || t > n / 2)
    return 2;
  U max = argc == 4 ? std::strtoull(argv[3], nullptr, 10) : 1ULL << 42;
  switch (n) {
  case 67:
    return !Field<67, 39>(t).solve(max);
  case 71:
    return !Field<71, 43>(t).solve(max);
  case 73:
    return !Field<73, 29>(t).solve(max);
  case 79:
    return !Field<79, 29>(t).solve(max);
  case 83:
    return !Field<83, 149>(t).solve(max);
  case 89:
    return !Field<89, 105>(t).solve(max);
  default:
    return 2;
  }
}
