// Signed order-three blocks. The correlation is adapted from
// weight-four-reduction/search.cpp and report-II/quartic/engine.hpp.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <numeric>
#include <omp.h>
#include <unordered_map>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
inline Wide product(U a, U b) {
  return (Wide)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a), _mm_cvtsi64_si128(b),
                                    0);
}
inline U reverse(U x) {
  x = __builtin_bswap64(x);
  x = ((x & 0x5555555555555555ULL) << 1) | ((x >> 1) & 0x5555555555555555ULL);
  x = ((x & 0x3333333333333333ULL) << 2) | ((x >> 2) & 0x3333333333333333ULL);
  return ((x & 0x0f0f0f0f0f0f0f0fULL) << 4) |
         ((x >> 4) & 0x0f0f0f0f0f0f0f0fULL);
}
struct Map {
  U tab[8][256];
  void init(const U *cols) {
    for (int i = 0; i < 8; i++) {
      tab[i][0] = 0;
      for (unsigned j = 1; j < 256; j++)
        tab[i][j] = tab[i][j & (j - 1)] ^ cols[8 * i + std::countr_zero(j)];
    }
  }
  U operator()(U x) const {
    return tab[0][x & 255] ^ tab[1][(x >> 8) & 255] ^ tab[2][(x >> 16) & 255] ^
           tab[3][(x >> 24) & 255] ^ tab[4][(x >> 32) & 255] ^
           tab[5][(x >> 40) & 255] ^ tab[6][(x >> 48) & 255] ^ tab[7][x >> 56];
  }
};
const U tails[] = {0,  0,  3,   3,  3,   5,  3,   3,   27, 3,  9,   5,  9,
                   27, 33, 3,   43, 9,   9,  39,  9,   5,  3,  33,  27, 9,
                   27, 39, 3,   5,  3,   9,  141, 75,  27, 5,  53,  63, 99,
                   17, 57, 9,   39, 89,  33, 27,  3,   33, 45, 113, 29, 75,
                   9,  71, 125, 71, 149, 17, 99,  123, 3,  39, 105, 3};

struct Task {
  int u, a, b, n, t, m = 0;
  U x = 0, y = 0;
};
struct Segment {
  U first;
  unsigned len;
};
struct Field {
  int n;
  U p, mask;
  Map coords, move;
  U mul(U a, U b) const {
    Wide z = product(a, b);
    while (z >> n)
      z = (U(z) & mask) ^ product(U(z >> n), p);
    return U(z);
  }
  U sq(U a) const { return mul(a, a); }
  U inv(U x) const {
    assert(x);
    U y = (U(1) << n) | p, a = 1, b = 0;
    while (x != 1) {
      assert(x);
      int k = int(std::bit_width(x)) - int(std::bit_width(y));
      if (k < 0) {
        std::swap(x, y);
        std::swap(a, b);
        k = -k;
      }
      x ^= y << k;
      a ^= b << k;
    }
    return a;
  }
  U power(U x, U e) const {
    U v = 1;
    while (e) {
      if (e & 1)
        v = mul(v, x);
      x = sq(x);
      e >>= 1;
    }
    return v;
  }
  Field(int m, int t) : n(m), p(tails[m]), mask((U(1) << n) - 1) {
    assert(2 <= m && m < 64);
    if (m <= 19)
      return;
    U rows[64][64] = {};
    for (int j = 0; j < m; j++) {
      U x = U(1) << j;
      for (int i = 0; i < m; i++) {
        rows[i][j] = x;
        x = sq(x);
      }
      assert(x == (U(1) << j));
    }
    move.init(rows[t % m]);
    for (U i = 1;; i++) {
      U seed = (i * 0x9e3779b97f4a7c15ULL) & mask;
      U cols[64] = {}, basis[64] = {};
      int rank = 0;
      for (int k = 0; k < m; k++) {
        for (int j = 0; j < m; j++)
          cols[k] |= U(std::popcount(rows[j][k] & seed) & 1) << j;
        U v = cols[k];
        while (v) {
          U &slot = basis[std::countr_zero(v)];
          if (slot)
            v ^= slot;
          else {
            slot = v;
            rank++;
            break;
          }
        }
      }
      if (rank == m) {
        coords.init(cols);
        break;
      }
    }
  }
  U hash(U x) const {
    U a = coords(x);
    U b = a & ((a << 1) | (a >> (n - 1)));
    Wide r = product(a, reverse(b) >> (64 - n));
    U c = U(r & mask) ^ U(r >> n);
    c ^= c >> 17;
    c *= 0x9e3779b97f4a7c15ULL;
    c ^= c >> 29;
    return c & mask;
  }
  U exponent(const Task &s) const {
    __int128 v = s.a + __int128(s.b) * (U(1) << (s.t % n));
    v %= __int128(mask);
    if (v <= 0)
      v += mask;
    return U(v);
  }
  U eval(U x, U e) const { return power(x, e) ^ power(x ^ 1, e); }
  bool small(Task &s) const {
    assert(n <= 19);
    std::vector<U> seen(mask + 1, 0);
    U e = exponent(s);
    for (U x = 0; x < mask; x += 2) {
      U z = eval(x, e);
      if (seen[z]) {
        s.x = x;
        s.y = seen[z] - 1;
        s.m = n;
        return true;
      }
      seen[z] = x + 1;
    }
    return false;
  }
  template <int a> U component(U x) const {
    static_assert(a == 1 || a == 3 || a == 5);
    if constexpr (a == 1)
      return x;
    if constexpr (a == 3)
      return mul(sq(x), x);
    return mul(sq(sq(x)), x);
  }
  template <int a, int b> std::pair<U, U> fraction(U x) const {
    if (x < 2)
      return {1, 1};
    U y = move(x);
    U X = component<std::abs(a)>(x), V = component<std::abs(b)>(y);
    U Y = component<std::abs(a)>(x ^ 1), W = component<std::abs(b)>(y ^ 1);
    if constexpr (a < 0 && b < 0)
      return {mul(X, V) ^ mul(Y, W), mul(mul(X, Y), mul(V, W))};
    if constexpr (a < 0)
      return {mul(V, Y) ^ mul(X, W), mul(X, Y)};
    return {mul(X, W) ^ mul(V, Y), mul(V, W)};
  }
  template <int a, int b> U step(U x) const {
    auto [p, q] = fraction<a, b>(x);
    return hash(mul(p, inv(q)));
  }
  template <int a, int b> bool join(Segment x, Segment y, Task &s) const {
    if (x.len < y.len)
      std::swap(x, y);
    U left = x.first, right = y.first;
    for (unsigned j = y.len; j < x.len; ++j)
      left = step<a, b>(left);
    if (left == right)
      return false;
    while (y.len--) {
      U l = step<a, b>(left), r = step<a, b>(right);
      if (l == r) {
        U e = exponent(s), f = eval(left, e), g = eval(right, e);
        for (int i = 0; i < n; i++) {
          if (g == f && (left ^ right) > 1) {
            s.x = left;
            s.y = right;
            s.m = n;
            return true;
          }
          right = sq(right);
          g = sq(g);
        }
        return false;
      }
      left = l;
      right = r;
    }
    std::abort();
  }
  template <int a, int b> bool solve(Task &s) const {
    static_assert(a < 0 || b < 0);
    assert(n > 19);
    U e = exponent(s);
    for (U j = 0; j < 12; j++) {
      auto [z, d] = fraction<a, b>(j);
      assert(d && mul(z, inv(d)) == eval(j, e));
      assert(hash(sq(j)) == hash(j));
    }
    constexpr unsigned L = 32;
    const int bits = std::max(3, n / 2 - 15);
    const U low = (U(1) << bits) - 1;
    const U limit = U(1) << ((n + 1) / 2 + 3);
    U X[L], num[L], den[L], pref[L], seed = 0;
    Segment st[L];
    std::unordered_map<U, Segment> seen;
    auto start = [&](unsigned i) {
      U v = ++seed * 0xd6e8feb86659fd93ULL;
      X[i] = (v ^ (v >> 29)) & mask;
      st[i] = {X[i], 0};
    };
    for (unsigned i = 0; i < L; i++)
      start(i);
    for (U j = 0; j < limit; j += L) {
      // Batch inversion with one field division.
      U v = 1;
      for (unsigned i = 0; i < L; i++) {
        auto f = fraction<a, b>(X[i]);
        num[i] = f.first;
        den[i] = f.second;
        pref[i] = v;
        v = mul(v, den[i]);
      }
      v = inv(v);
      for (int i = L - 1; i >= 0; i--) {
        X[i] = hash(mul(num[i], mul(v, pref[i])));
        v = mul(v, den[i]);
      }
      for (unsigned i = 0; i < L; i++) {
        ++st[i].len;
        if (!(X[i] & low)) {
          auto [it, inserted] = seen.emplace(X[i], st[i]);
          if (!inserted && join<a, b>(it->second, st[i], s))
            return true;
          start(i);
        } else if (st[i].len > (low + 1) * 12)
          start(i);
      }
    }
    return false;
  }
  bool choose(Task &s) const {
#define SOLVE(A, B)                                                            \
  if (s.a == (A) && s.b == (B))                                                \
  return solve<A, B>(s)
    SOLVE(-5, -1);
    SOLVE(-5, 3);
    SOLVE(-3, -3);
    SOLVE(-3, -1);
    SOLVE(-3, 3);
    SOLVE(-3, 5);
    SOLVE(-1, -5);
    SOLVE(-1, -3);
    SOLVE(-1, -1);
    SOLVE(3, -5);
    SOLVE(3, -3);
    SOLVE(5, -3);
#undef SOLVE
    std::abort();
  }
};

int main() {
  // Entries are u, a, b, first degree settled by the analytic inequality.
  std::vector<Task> tasks;
  int u, a, b, limit;
  while (std::cin >> u >> a >> b >> limit) {
    assert((u == 1 || u == 2) && limit <= 64);
    for (int n = 3; n < limit; n++)
      if (n % 3) {
        int t = 0;
        while ((3 * t) % n != u)
          t++;
        tasks.push_back({u, a, b, n, t});
      }
  }
#pragma omp parallel for schedule(dynamic)
  for (unsigned i = 0; i < tasks.size(); i++) {
    Task &s = tasks[i];
    for (int m = 2; m <= 19; m++)
      if (s.n % m == 0 && Field(m, s.t).small(s))
        break;
    if (!s.m && s.n > 19) {
      Field f(s.n, s.t);
      if (!f.choose(s)) {
        fprintf(stderr, "Search incomplete %d %d %d %d\n", s.u, s.a, s.b, s.n);
        s.m = -1;
      } else {
        assert((s.x ^ s.y) > 1 &&
               f.eval(s.x, f.exponent(s)) == f.eval(s.y, f.exponent(s)));
        fprintf(stderr, "Solved %d %d %d %d\n", s.u, s.a, s.b, s.n);
      }
    }
  }
  puts("u,a,b,n,t,m,tail,x,y");
  for (auto s : tasks) {
    if (s.m < 0)
      return 1;
    if (s.m)
      std::cout << s.u << ',' << s.a << ',' << s.b << ',' << s.n << ',' << s.t
                << ',' << s.m << ',' << tails[s.m] << ',' << s.x << ',' << s.y
                << '\n';
    else
      fprintf(stderr, "APN %d %d %d %d\n", s.u, s.a, s.b, s.n);
  }
}
