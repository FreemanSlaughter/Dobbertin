// Adapted from ../quartic-zonotope/generate.cpp for vertical cuts.
#include <algorithm>
#include <array>
#include <cassert>
#include <climits>
#include <cmath>
#include <iostream>
#include <vector>

#include <bit>

using namespace std;
using U = unsigned;
using L = long long;
// Signed determinants and half-matrices are bounded in the verifier.
// Unsigned products and sums use their residues modulo 2^128.
using Z = __uint128_t;
struct Mat {
  L v[8][8] = {};
  Mat operator*(const Mat &b) const {
    Mat h;
    for (int i = 0; i < 8; i++)
      for (int k = 0; k < 8; k++)
        if (v[i][k])
          for (int j = 0; j < 8; j++)
            h.v[i][j] += v[i][k] * b.v[k][j];
    return h;
  }
};
// n is the cycle length. The binary dimension is called degree below.
struct Zone {
  int n, s;
  U all;
  L w[16][16] = {};
  Mat basic[16][9];
  vector<L> dt;
  int power9[10] = {1};
  vector<Mat> left, right;
  vector<int> first, second;
  static int num(U m) { return popcount(m); }
  static int idx(U m) { return countr_zero(m); }
  static U low(U m) { return m & -m; }
  static bool bit(U m, int i) { return m >> i & 1; }
  // Determinant with row and column bitmasks.
  L det(U I, U J) {
    L &d = dt[(I << n) | J];
    if (d != LLONG_MIN)
      return d;
    if (!I)
      return d = 1;
    U row = low(I);
    int i = idx(I);
    L total = 0;
    int sign = 1;
    for (U jj = J; jj; jj ^= low(jj)) {
      int j = idx(jj);
      if (w[i][j])
        total += sign * w[i][j] * det(I ^ row, J ^ low(jj));
      sign = -sign;
    }
    assert(llabs(total) < (1LL << 60));
    return d = total;
  }
  void init() {
    all = (1U << n) - 1;
    dt.assign(1ULL << (2 * n), LLONG_MIN);
    for (int i = 0; i < n; i++) {
      for (int k = 0; k < 4; k++)
        w[i][(i + k) % n] += 1LL << ((i + k) * s / n - i * s / n);
      for (int r = 0; r < 3; r++)
        for (int c = 0; c < 3; c++) {
          auto &m = basic[i][3 * r + c];
          for (U a = 0; a < 8; a++)
            for (U b = 0; b < 16; b++) {
              if ((a & b) || (!r && b) || (r == 2 && !b))
                continue;
              U use = (a | b) & 1;
              if ((!c && use) || (c == 2 && !use))
                continue;
              int fact[] = {1, 1, 2, 6, 24};
              L val = fact[num(b)];
              for (int k = 0; k < 4; k++)
                if (bit(b, k))
                  val <<= ((i + k) * s / n - i * s / n);
              if (c == 1 && !use)
                val = -val;
              m.v[a][(a | b) >> 1] += val;
            }
        }
    }
    for (int i = 1; i < 10; i++)
      power9[i] = 9 * power9[i - 1];
    first.assign(power9[n / 2], -1);
    second.assign(power9[n - n / 2], -1);
  }
  const Mat &get(U key, int from, int to, vector<int> &ind, vector<Mat> &ms) {
    auto &p = ind[key];
    if (p != -1)
      return ms[p];
    Mat m = basic[from][key % 9];
    key /= 9;
    for (int i = from + 1; i < to; i++) {
      m = m * basic[i][key % 9];
      key /= 9;
    }
    p = ms.size();
    ms.push_back(m);
    return ms.back();
  }
  // For each row and column use ternary status forbidden, optional,
  // required. Two short matrix products suffice for the cyclic trace.
  // Present columns must be filled on the X side (mode 2), and
  // carry the optional factor (q_j - 1) on the Y side (mode 1).
  Z moment(U r, U c, U I, U J, U mode) {
    U key[2] = {};
    for (int i = n - 1; i >= 0; i--) {
      U z = i >= n / 2;
      key[z] = 9 * key[z] + 3 * (bit(I, i) ? 1 : 2 * bit(r, i)) +
               (bit(J, i) ? bit(c, i)*mode : mode);
    }
    auto &a = get(key[0], 0, n / 2, first, left);
    auto &b = get(key[1], n / 2, n, second, right);
    Z ans = 0;
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 8; j++)
        ans += Z(a.v[i][j]) * Z(b.v[j][i]);
    return ans;
  }

  pair<Z, long long> work() {
    long long cnt = 0;
    Z total = 0;
    vector<vector<U>> sets(n + 1);
    for (U I = 0; I <= all; I++)
      sets[num(I)].push_back(I);
    for (auto &M : sets)
      for (U I : M)
        for (U J : M) {
          L D = det(I, J);
          if (!D)
            continue;
          ++cnt;
          U r = 0, c = 0;
          // Signs from the first nonzero cofactor for each column.
          int a = 0;
          for (U jj = J; jj; jj ^= low(jj), a++) {
            int b = 0;
            for (U ii = I; ii; ii ^= low(ii), b++) {
              L d = det(I ^ low(ii), J ^ low(jj));
              if (!d)
                continue;
              if (((d < 0) ^ (D < 0)) == ((a + b) & 1))
                c |= low(jj);
              break;
            }
          }
          // The leading term of each reduced cost is decided by the
          // first earlier row which can be exchanged with this row.
          for (U ii = all ^ I; ii; ii ^= low(ii)) {
            U x = low(ii);
            bool use = true;
            for (U jj = I & (x - 1); jj; jj ^= low(jj)) {
              L d = det(I ^ low(jj) ^ x, J);
              if (!d)
                continue;
              use = ((d < 0) ^ (D < 0)) != ((num(jj) - 1) & 1);
              break;
            }
            if (use)
              r |= x;
          }
          Z A = moment(r, c, I, J, 2);
          if (A) {
            Z B = moment(all ^ r, J ^ c, I, J, 1);
            if (B) {
              total += A * B * llabs(D);
            }
          }
        }
    return {total, cnt};
  }
};
void pr(Z a) {
  if (a >= 10)
    pr(a / 10);
  cout << int(a % 10);
}
int main() {
  const int cases[][4] = {{67, 25, 8, 1}, {67, 29, 7, 2}, {83, 25, 10, 1},
                          {83, 35, 7, 4}, {97, 9, 11, 2}, {97, 10, 10, 3},
                          {127, 11, 12, 5}};
  cout << "n,t,length,s,bound,minors\n";
  for (const auto &[degree, t, n, s] : cases) {
    Zone g;
    g.n = n;
    g.s = s;
    assert(4 <= n && n <= 12);
    g.init();
    auto [a, count] = g.work();
    assert(a > 0 && a < (Z(1) << 64) && a * a < (Z(1) << degree));
    cout << degree << "," << t << "," << n << "," << s << ",";
    pr(a);
    cout << "," << count << "\n";
  }
}
