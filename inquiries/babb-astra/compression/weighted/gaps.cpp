// Independent proof by three successive gaps. Try all orientations,
// and use signed pairwise intervals about the doubled midpoints.
// Run with a lower degree, and optionally an exclusive upper degree.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
namespace {
using I = std::int64_t;
constexpr I unit = I(1) << 26, bins = 4096, one = I(1) << 30;
std::array<I, bins> table;

void initialize() {
  // Floor each Taylor term at a lower argument than log(2) * j/bins.
  // Inverting and rounding upwards bounds 2^(-j/bins).
  for (I j = 0; j < bins; ++j) {
    I arg = one * 693 * j / (1000 * bins);
    I term = one, den = one;
    for (I r = 1; r <= 5; r++) {
      term = term * arg / (r * one);
      den += term;
    }
    table[j] = (one * one + den - 1) / den;
  }
}
struct Cut {
  I h, limit;
};
struct Degree {
  I n, d;
  std::vector<Cut> cuts;
  Degree(I degree, I denominator) : n(degree), d(denominator) {
    for (I h = 1; 10 * h <= n; h++) {
      // Strict upper endpoint required. Round down only once.
      I lim = (1000 * n - 4115 * h) * d / (4000 * n);
      if (lim > 0)
        cuts.push_back({h, lim});
    }
  }
  template <bool Real> inline I reduce(I u) const {
    if constexpr (Real)
      return ((u + d / 2) & (d - 1)) - d / 2;
    return (u + d / 2) % d - d / 2;
  }
  inline I cost(I slack, I h) const {
    I q = (n * slack * bins) / (h * d);
    if (q >= bins * 30)
      return 1;
    I k = q / bins;
    return ((table[q % bins] - 1) >> k) + 1;
  }
  template <bool Real> bool covers(I a, I b, I c, I w) const {
    // The six signed differences are enclosed modulo one. If they all
    // have distance <1/4 from zero, the chosen lifts are compatible.
    for (auto [h, L] : cuts) {
      const I r = h * w;
      if (3 * r >= L)
        break;
      const I x = reduce<Real>(h * a);
      if (std::abs(x) + r >= L)
        continue;
      const I y = reduce<Real>(h * b);
      if (std::abs(y) + r >= L)
        continue;
      const I z = reduce<Real>(h * c);
      if (std::abs(z) + r >= L)
        continue;
      const I xy = x + y, yz = y + z, xyz = x + y + z;
      if (std::abs(xy) + 2 * r >= L || std::abs(yz) + 2 * r >= L ||
          std::abs(xyz) + 3 * r >= L)
        continue;
      const I diff[4][4] = {{0, x + r, xy + 2 * r, xyz + 3 * r},
                            {r - x, 0, y + r, yz + 2 * r},
                            {2 * r - xy, r - y, 0, z + r},
                            {3 * r - xyz, 2 * r - yz, r - z, 0}};
      bool good = true;
      for (int i = 0; i < 4 && good; i++) {
        I u = diff[i][(i + 1) % 4], v = diff[i][(i + 2) % 4],
          t = diff[i][(i + 3) % 4];
        // Only rows that could start at the minimum matter.
        if (std::min({u, v, t}) < 0)
          continue;
        if (cost(L - u, h) + cost(L - v, h) + cost(L - t, h) >= one)
          good = false;
      }
      if (good)
        return true;
    }
    return false;
  }
};

struct Cover {
  Degree continuous;
  std::vector<Degree> grids;
  I tested = 0, depth = 0, leaves = 0, points = 0, remaining = 0;
  Cover(int start, int end) : continuous(start, 2 * unit) {
    for (int n = start; n < end; n++) {
      bool prime = true;
      for (int p = 2; p * p <= n; p++)
        if (n % p == 0)
          prime = false;
      if (prime)
        grids.emplace_back(n, n);
    }
  }
  void grid(I a, I b, I c, I side) {
    ++leaves;
    for (auto &field : grids) {
      I n = field.n;
      auto ceil = [n, side](I a) {
        I k = (n * a + unit - 1) / unit;
        return k * unit <= n * (a + side) ? k : I(0);
      };
      I x = ceil(a);
      if (!x)
        continue;
      I y = ceil(b);
      if (!y)
        continue;
      I z = ceil(c);
      if (!z)
        continue;
      if (x + y + z + std::max({x, y, z}) > n)
        continue;
      ++points;
      if (!field.covers<false>(x, y, z, 0)) {
        ++remaining;
        std::cout << n << " " << x << " " << x + y << " " << x + y + z
                  << " 1\n";
      }
    }
  }
  bool split(I a, I b, I c, I w, I level) {
    if (a + b + c + std::max({a, b, c}) > unit)
      return true;
    ++tested;
    depth = std::max(depth, level);
    if (continuous.covers<true>(2 * a + w, 2 * b + w, 2 * c + w, w))
      return true;
    if (!grids.empty() && level == 12) {
      grid(a, b, c, w);
      return true;
    }
    if (w == 1)
      return false;
    I t = w / 2;
    for (I x : {a, a + t})
      for (I y : {b, b + t})
        for (I z : {c, c + t})
          if (!split(x, y, z, t, level + 1))
            return false;
    return true;
  }
};
} // namespace
int main(int argc, char **argv) {
  if (argc != 2 && argc != 3)
    return 2;
  int start = std::atoi(argv[1]), end = argc == 3 ? std::atoi(argv[2]) : 0;
  if (start < 59 || start > 4000 || (argc == 3 && (end <= start || end > 4000)))
    return 2;
  initialize();
  Cover s(start, end);
  bool ok = s.split(0, 0, 0, unit, 0);
  std::cerr << "Gaps: " << start << " ok=" << ok << " cubes=" << s.tested
            << " depth=" << s.depth << " leaves=" << s.leaves
            << " points=" << s.points << " residual=" << s.remaining << "\n";
  return ok ? 0 : 1;
}
