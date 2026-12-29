// First weighted cover. Split closed cubes of the three positions.
// Arguments are lower and optional exclusive upper degree. With one
// argument prove a continuous cover. With two, report prime-grid points
// which still need a separate test, with a bit mask for the two signs.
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
using namespace std;
using I = int64_t;
constexpr I D = I(1) << 28, R = I(1) << 48, K = 1 << 13;
struct Choice {
  I h, limit;
};
struct Cover {
  vector<Choice> trial;
  I n, cap, powers[K];
  vector<I> band;
  long long leaves = 0, points = 0, output = 0;
  long long boxes = 0;
  int depth = 0, used = 0;
  // Floor the exponent magnitude to 1/K. The table rounds upward.
  // An extra unit after the shift covers the discarded bits.
  inline I term(I v, I h) const {
    auto q = (v * n * K) / (D * h);
    return q >= 48 * K ? 1 : 1 + (powers[q % K] >> (q / K));
  }
  inline bool fits(I h, I lim, I x, I y, I z) const {
    return term(lim - x, h) + term(lim - y, h) + term(lim - z, h) < R;
  }
  inline I center(I x) const { return ((x + D / 2) & (D - 1)) - D / 2; }
  void grid(I a, I b, I c, I w, int signs) {
    ++leaves;
    for (auto m : band) {
      auto one = [=](I u) {
        I t = (m * u + D - 1) / D;
        return t * D <= (u + w) * m ? t : 0;
      };
      I i = one(a);
      if (!i)
        continue;
      I j = one(b);
      if (j <= i)
        continue;
      I k = one(c);
      if (k <= j || k >= m || i > k - j || max({i, j - i, k - j}) > m - k)
        continue;
      ++points;
      auto to = [=](I u) { return (u * D + m - 1) / m; };
      int test = signs;
      for (auto [h, L] : trial) {
        auto centered = [=](I u) { return (u * h + m / 2) % m - m / 2; };
        I x = centered(i);
        if (4 * abs(x) >= m)
          continue;
        I y = centered(j), z = centered(k);
        I low = min({I(0), x, y, z}), high = max({I(0), x, y, z});
        if (to(high - low) >= L)
          continue;
        I lo = min({x, y, z}), hi = max({x, y, z}), mid = x + y + z - lo - hi;
        if ((test & 1) &&
            fits(h, L, to(hi - low), to(mid - low), to(max(lo, I(0)) - low)))
          test ^= 1;
        if ((test & 2) &&
            fits(h, L, to(high - lo), to(high - mid), to(high - min(I(0), hi))))
          test ^= 2;
        if (!test)
          break;
      }
      if (test) {
        ++output;
        cout << m << " " << i << " " << j << " " << k << " " << test << "\n";
      }
    }
  }
  bool cover(I a, I b, I c, I w, int dep, int signs) {
    if (a > b + w || b > c + w || a + c > D || b + c > D + a + w ||
        2 * c > D + b + w || a + b > c + w)
      return true;
    ++boxes;
    depth = max(depth, dep);
    for (auto [h, L] : trial) {
      I W = h * w;
      if (W >= L)
        break;
      I x = center(h * a);
      if (x <= -L || x + W >= L)
        continue;
      I y = center(h * b);
      if (y <= -L || y + W >= L)
        continue;
      I z = center(h * c);
      if (z <= -L || z + W >= L)
        continue;
      I lo = min({x, y, z}), hi = max({x, y, z});
      if (hi + W - lo >= L)
        continue;
      // Upper bounds on the largest three directed distances from an end.
      I mid = x + y + z - lo - hi;
      I u = min(I(0), lo), v = max(I(0), hi + W);
      int old = signs;
      if ((signs & 1) &&
          fits(h, L, hi + W - u, mid + W - u, max(lo + W, I(0)) - u))
        signs ^= 1;
      if ((signs & 2) && fits(h, L, v - lo, v - mid, v - min(I(0), hi)))
        signs ^= 2;
      if (old != signs)
        used = max(used, int(h));
      if (!signs)
        return true;
    }
    if (dep == 12 && !band.empty()) {
      grid(a, b, c, w, signs);
      return true;
    }
    if (w == 1) {
      cerr << "open " << a << " " << b << " " << c << " " << signs << "\n";
      return false;
    }
    w /= 2;
    for (int k = 0; k < 8; k++)
      if (!cover(a + w * (k & 1), b + w * ((k >> 1) & 1), c + w * (k >> 2), w,
                 dep + 1, signs))
        return false;
    return true;
  }
  explicit Cover(I start) : n(start), cap(start / 10) {
    // verify.py certifies that the step raised to K is at least 1/2.
    constexpr I step = 281451161362437;
    powers[0] = R;
    for (I i = 1; i < K; i++)
      powers[i] = I((__int128_t(powers[i - 1]) * step + R - 1) / R);
    for (I h = 1; h <= cap; h++) {
      I L = D * (1000 * n - 4115 * h) / (4000 * n);
      assert(L > 0 && 4 * L < D);
      trial.push_back({h, L});
    }
  }
};
int main(int argc, char **argv) {
  if (argc != 2 && argc != 3)
    return 2;
  int start = atoi(argv[1]);
  if (start < 59 || start > 4000)
    return 2;
  Cover s(start);
  if (argc == 3) {
    int B = atoi(argv[2]);
    assert(B <= 4096 && s.n < B);
    for (int m = s.n; m < B; ++m) {
      bool prime = true;
      for (int p = 2; p * p <= m; p++)
        if (m % p == 0)
          prime = false;
      if (prime)
        s.band.push_back(m);
    }
  }
  bool ok = s.cover(0, 0, 0, D, 0, 3);
  cerr << "Positions: " << s.n << " ok=" << ok << " cubes=" << s.boxes
       << " depth=" << s.depth << " max=" << s.used << " leaves=" << s.leaves
       << " points=" << s.points << " residual=" << s.output << "\n";
  return !ok;
}
