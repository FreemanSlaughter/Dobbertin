// Exhaust the pairs by Frobenius orbits in polynomial coordinates.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using U = std::uint32_t;
using V = std::uint64_t;

template <unsigned n, unsigned tail> struct Field {
  static_assert(n < 32);
  constexpr static U q = U(1) << n, f = q | tail;
  constexpr static int t = ((3 - n % 3) * n + 1) / 3;
  static U mul(U x, U y) {
    U z = 0;
    while (y) {
      if (y & 1)
        z ^= x;
      y >>= 1;
      x <<= 1;
      if (x >= q)
        x ^= f;
    }
    return z;
  }
  static U inv(U x) {
    assert(x);
    U a = f, b = x, s = 0, r = 1;
    while (b != 1) {
      if (a < b) {
        std::swap(a, b);
        std::swap(s, r);
      }
      unsigned j = std::countl_zero(b) - std::countl_zero(a);
      a ^= b << j;
      s ^= r << j;
    }
    assert(mul(r, x) == 1);
    return r;
  }
  struct Frob {
    U low[65536]{}, high[65536]{};
    explicit Frob(int j) {
      for (U b = 0; b < n; b++) {
        U y = U(1) << b;
        for (int i = 0; i < j; i++)
          y = mul(y, y);
        auto *p = b < 16 ? low : high;
        U z = U(1) << (b % 16);
        for (U v = 0; v < z; v++)
          p[v + z] = p[v] ^ y;
      }
    }

    inline U operator()(U x) const { return low[x & 65535] ^ high[x >> 16]; }
  };
  void run() {
    const Frob square(1), rotate(t);
    std::vector<V> seen((q / 2 + 63) / 64);
    std::vector<unsigned char> counts(q / 2);
    std::array<V, 10> bins{};
    bins[0] = q;
    auto record = [&](U b) {
      auto &key = counts[b >> 1];
      int shift = (b & 1) * 4;
      int s = (key >> shift) & 15;
      assert(s < 9);
      key += 1 << shift;
      bins[s]--;
      bins[s + 1]++;
    };
    record(1);
    V total = 1, orbits = 0;
    for (U h = 1; h < q / 2; h++) {
      if ((seen[h >> 6] >> (h & 63)) & 1)
        continue;
      ++orbits;
      U x = h * 2, z = rotate(x), p = mul(x, z);
      U b = inv(p) ^ inv(p ^ x ^ z ^ 1);
      for (unsigned i = 0; i < n; i++) {
        U k = x >> 1;
        V flag = V(1) << (k & 63);
        assert(!(seen[k >> 6] & flag));
        seen[k >> 6] |= flag;
        record(b);
        x = square(x);
        b = square(b);
        total++;
      }
      assert(x == h * 2);
    }
    assert(total == q / 2 && n * orbits + 1 == total);
    std::cout << n << ',' << t << ',' << tail << ',' << orbits;
    for (V v : bins)
      std::cout << ',' << v;
    std::cout << std::endl;
  }
};

int main() {
  std::cout << "n,t,tail,nonzero_pair_orbits,N0,N1,N2,N3,N4,N5,N6,N7,N8,N9\n";
  Field<29, 5>().run();
  Field<31, 9>().run();
}
