// Search for a derivative fiber with all nine nonzero translation pairs.
// The independent certificate checks use neither normal bases nor necklaces.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <vector>

using U = std::uint64_t;
using Wide = __uint128_t;
inline Wide clmul(U a, U b) {
  return Wide(
      _mm_clmulepi64_si128(_mm_cvtsi64_si128(a), _mm_cvtsi64_si128(b), 0));
}
struct Linear {
  U table[5][256]{};
  void init(const U *columns) {
    for (unsigned i = 0; i < 5; i++)
      for (unsigned j = 1; j < 256; j++)
        table[i][j] =
            table[i][j & (j - 1)] ^ columns[8 * i + std::countr_zero(j)];
  }
  U operator()(U x) const {
    U y = 0;
    for (int j = 0; j < 5; j++)
      y ^= table[j][(x >> (8 * j)) & 255];
    return y;
  }
};

struct Search {
  const int n, t;
  const U tail, mask;
  Linear poly, normal, numerator;
  U mul(U a, U b) const {
    Wide p = clmul(a, b);
    U u = (U(p) & mask) ^ U(clmul(U(p >> n), tail));
    return (u & mask) ^ U(clmul(u >> n, tail));
  }
  U power(U x, U d) const {
    U y = 1;
    for (; d; d >>= 1, x = mul(x, x))
      if (d & 1)
        y = mul(y, x);
    return y;
  }
  U rotate(U x, int j) const { return ((x << j) & mask) ^ (x >> (n - j)); }
  U representative(U x) const {
    U a = x;
    for (int j = 1; j < n; j++) {
      x = rotate(x, 1);
      a = std::min(a, x);
    }
    return a;
  }

  Search(int degree, U low)
      : n(degree), t((n * (3 - n % 3) + 1) / 3), tail(low),
        mask((U(1) << n) - 1) {
    assert(3 * t % n == 1 && n <= 40 &&
           n >= 2 * ((int)std::bit_width(tail) - 1));
    U f[40]{}, c[40]{}, h[40]{};
    for (U seed = 1;; seed++) {
      U rows[40]{}, vectors[40]{};
      int rank = 0;
      U x = (seed * 0xd6e8feb86659fd93ULL) & mask;
      for (int j = 0; j < n; j++) {
        f[j] = x;
        U a = x, b = U(1) << j;
        while (a) {
          int i = std::countr_zero(a);
          if (!rows[i]) {
            rows[i] = a;
            vectors[i] = b;
            rank++;
            break;
          }
          a ^= rows[i];
          b ^= vectors[i];
        }
        x = mul(x, x);
      }
      if (rank != n)
        continue;
      for (int j = 0; j < n; j++) {
        U a = U(1) << j, b = 0;
        while (a) {
          int i = std::countr_zero(a);
          a ^= rows[i];
          b ^= vectors[i];
        }
        c[j] = b;
      }
      break;
    }
    poly.init(f);
    normal.init(c);
    for (int j = 0; j < n; j++) {
      assert(normal(f[j]) == (U(1) << j));
      assert(mul(f[j], f[j]) == f[(j + 1) % n]);
      for (int k = 0; k < t; k++)
        h[j] ^= f[(j + k) % n];
    }
    numerator.init(h);
    assert(poly(mask) == 1);
  }
  struct Input {
    U w, prefix, den;
    int period;
  };
  Input batch[512];
  int pending = 0;
  std::vector<unsigned char> counts;
  U wanted = 0, zero = 0, one = 1, inputs = 0;
  std::vector<U> roots;

  void tally(U w, int period, U b) {
    ++inputs;
    if (!b) {
      zero += period;
      return;
    }
    if (b == mask) {
      one += period;
      return;
    }
    U key = representative(b);
    if (!key || key >= counts.size())
      return;
    if (!wanted) {
      if (rotate(key, 1) == key)
        return;
      int orbit = n;
      for (int k = 1; k <= period / 2; k++)
        if (period % k == 0 && rotate(key, k) == key) {
          orbit = k;
          break;
        }
      orbit = std::min(period, orbit);
      assert(period % orbit == 0);
      counts[key] += period / orbit;
      assert(counts[key] <= 9);
      return;
    }
    if (key != wanted)
      return;
    U z = w;
    for (int k = 1; k < n; k *= 2)
      z ^= z << k;
    z &= mask;
    assert((rotate(z, 1) ^ z) == w);
    for (int k = 0; k < period; k++) {
      if (rotate(b, k) != key)
        continue;
      U x = poly(rotate(z, k)) & ~U(1);
      U d = mask - 1 - (U(1) << t);
      assert((power(x, d) ^ power(x ^ 1, d)) == poly(wanted));
      roots.push_back(x);
    }
  }
  void flush() {
    if (!pending)
      return;
    U h = 1;
    for (int i = 0; i < pending; i++) {
      auto &v = batch[i];
      v.prefix = h;
      v.den = mul(poly(v.w), poly(rotate(v.w, t)));
      h = mul(h, v.den);
    }
    U r = power(h, mask - 1);
    for (int i = pending - 1; i >= 0; i--) {
      auto &v = batch[i];
      U value = mul(mul(v.prefix, r), 1 ^ numerator(v.w));
      r = mul(r, v.den);
      tally(v.w, v.period, normal(value));
    }
    assert(r == 1);
    pending = 0;
  }

  int word[41]{};
  void necklaces(int i, int p, U bits) {
    if (i > n) {
      if (n % p == 0 && bits && !(std::popcount(bits) & 1)) {
        batch[pending++] = {bits, 0, 0, p};
        if (pending == 512)
          flush();
      }
      return;
    }
    word[i] = word[i - p];
    necklaces(i + 1, p, (bits << 1) | word[i]);
    if (word[i] == 0) {
      word[i] = 1;
      necklaces(i + 1, i, (bits << 1) | 1);
    }
  }
  // In a full census retain the smallest rotation of every nonconstant
  // output. All these rotations have a zero in their most significant bit.
  void census() {
    counts.resize(U(1) << (n - 1));
    necklaces(1, 1, 0);
    flush();
    std::array<U, 10> freq{};
    assert(zero == (n % 2 == 0) && one == 1);
    freq[zero]++;
    freq[one]++;
    for (U x = 1; x < counts.size(); x++) {
      if (!counts[x])
        continue;
      int k = 1;
      while (rotate(x, k) != x)
        ++k;
      freq[counts[x]] += k;
    }
    U num = 0;
    for (int i = 1; i <= 9; i++)
      num += freq[i];
    freq[0] = mask + 1 - num;
    std::cout << n << ',' << t << ',' << tail << ',' << inputs;
    for (U v : freq)
      std::cout << ',' << v;
    std::cout << '\n';
  }
  void scan(int width) {
    counts.resize(U(1) << std::min(n - 1, width));
    necklaces(1, 1, 0);
    flush();
    auto found = std::find(counts.begin(), counts.end(), 9);
    if (found == counts.end()) {
      std::cerr << "No witness retained at n=" << n << '\n';
      return;
    }
    wanted = found - counts.begin();
    necklaces(1, 1, 0);
    flush();
    std::sort(roots.begin(), roots.end());
    assert(roots.size() == 9 &&
           std::adjacent_find(roots.begin(), roots.end()) == roots.end());
    std::cout << n << ',' << t << ',' << tail << ',' << poly(wanted);
    for (U x : roots)
      std::cout << ',' << x;
    std::cout << std::endl;
  }
};
int main(int argc, char **argv) {
  if (argc == 1) {
    std::cout << "n,t,tail,nonzero_pair_orbits,N0,N1,N2,N3,N4,N5,N6,N7,N8,N9\n";
    constexpr int small[] = {3,  5, 3,  27, 9, 5,  27, 33,
                             43, 9, 39, 9,  3, 33, 9,  27};
    int i = 0;
    for (int j = 4; j < 28; j++)
      if (j % 3) {
        Search run(j, small[i++]);
        run.census();
      }
    return 0;
  }
  if (argc != 4)
    return 1;
  int n = std::atoi(argv[1]);
  int width = std::atoi(argv[3]);
  if (n < 17 || n > 40 || n % 3 == 0 || width < 1 || width > 31)
    return 1;
  Search run(n, std::stoull(argv[2]));
  run.scan(width);
}
