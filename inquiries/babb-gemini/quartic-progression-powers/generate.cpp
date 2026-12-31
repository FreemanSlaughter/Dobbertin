#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <climits>
#include <cstdint>
#include <iostream>
#include <memory>
#include <unordered_map>
#include <vector>
using namespace std;
// The generator only needs the residue of each answer modulo 2^64.
// Python independently evaluates the full signed sum in exact integers.
using Z = uint64_t;
using L = int64_t;
using U = unsigned;
int idx(U m) { return countr_zero(m); }
U low(U m) { return m & -m; }
int num(U m) { return popcount(m); }
struct Mat {
  Z a[8][8] = {};
  Mat operator*(const Mat &b) const {
    Mat c;
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 8; j++)
        if (a[i][j])
          for (int k = 0; k < 8; k++)
            c.a[i][k] += a[i][j] * b.a[j][k];
    return c;
  }
  bool any() const {
    for (auto &r : a)
      for (auto z : r)
        if (z)
          return true;
    return false;
  }
};
// A local option is an outer product of two three-bit transfers.
struct Term {
  int x, y, sign;
};
struct Calc {
  int n, sel, m, ns;
  int ar[14];
  int W[18][24] = {}, col[24], alt[14], H[25] = {};

  vector<int> ds;
  vector<L> tab;
  vector<int> base, offset;
  Mat step[14][512];
  bool useful[14][512];
  vector<Term> options[14];
  unordered_map<Z, Mat> cache[2];
  // c denotes a forbidden, optional (-1) or required column.
  // r,a denote a forbidden, optional or required side of a main
  // or joint row. k is a label mask F=1, L=2, O=4.
  // h=1 uses A, h=2 uses C in the paper.
  int code(int c, int r, int k, int a, int h) {
    return ((((c * 3 + r) * 5 + k) * 3 + a) * 3 + h - 1);
  }
  void gen(int i, int c, int r, int k, int a0, int h0) {
    auto &mat = step[i][code(c, r, k, a0, h0)];
    int d = ds[i];
    int fact[] = {1, 1, 2, 6, 24};
    for (int b = 0; b < 16; b++) {
      if ((!r && b) || (r == 2 && !b))
        continue;
      for (int tag = 1; tag <= 4; tag *= 2)
        if (k & tag) {
          if ((tag == 2 && (b & 1)) || (tag == 4 && b) || (d == 1 && tag != 1))
            continue;
          for (int t = 0; t < 16; t += 2) {
            if ((t & b) || (d == 1 && t))
              continue;
            int u = num(t);
            for (int e = 0; e < 2; e++) {
              // b, v, t and e select ordinary, joint, pure and
              // projection slots, respectively.
              if (e && b & 1)
                continue;
              if ((h0 == 1 && tag == 4) || (h0 == 2 && tag == 2))
                continue;
              if (e && (!t || h0 == 1))
                continue;
              L val =
                  !t ? int(tag == 1) : (tag == 1 ? -1 : 1) * (e ? d : d - 1);
              if (!val)
                continue;
              for (int v = 0; v < 16; v += 2) {
                if (((t | b) & v) || (!a0 && v) || (a0 == 2 && !v))
                  continue;
                L coef = val * fact[num(b)] * fact[u] * fact[num(v)];
                for (int j = 0; j < 4; j++) {
                  if (b >> j & 1)
                    coef *= W[i][(i + j) % n];
                  if ((t | v) >> j & 1)
                    coef *= W[i][(i + j) % n] / d;
                }
                int mask = t | b | e | v;
                for (int a = 0; a < 8; a++) {
                  if (a & mask)
                    continue;
                  int use = (a | mask) & 1;
                  if ((c == 0 && use) || (c == 2 && !use))
                    continue;
                  mat.a[a][(a | mask) >> 1] += c == 1 && !use ? -coef : coef;
                }
              }
            }
          }
        }
    }
    useful[i][code(c, r, k, a0, h0)] = mat.any();
  }

  void init() {

    m = n;
    ds.resize(n, 1);
    for (int i = 0; i < n; i++) {
      col[i] = i;
      for (int j = 0; j < 4; j++)
        W[i][(i + j) % n] = 1 << (H[i + j] - H[i]);
      if (H[i + 1] > H[i] && (sel >> i & 1)) {
        ds[i] = W[i][(i + 1) % n];
        alt[i] = m;
        col[m++] = i;
      } else
        alt[i] = -1;
    }
    ns = n;
    for (int i = 0; i < n; i++)
      ar[i] = alt[i] >= 0 && (sel >> i & 1) ? ns++ : -1;
    for (int i = 0; i < n; i++) {
      for (int j = n; j < m; j++)
        W[i][j] = col[j] == i ? 0 : W[i][col[j]];
      for (int c = 0; c < 3; c++)
        for (int r = 0; r < 3; r++)
          for (int k = 1; k <= 4; k++)
            for (int a = 0; a < 3; a++)
              for (int h = 1; h <= 2; h++)
                gen(i, c, r, k, a, h);
      if (ar[i] >= 0)
        for (int j = 0; j < m; j++)
          W[ar[i]][j] = col[j] == i ? 0 : W[i][j] / ds[i];
    }
    assert(ns == m && m <= 14);
    vector<int> hits(m + 1);
    for (U J = 0; J < (1U << m); J++)
      offset.push_back(hits[num(J)]++);
    int sum = 0;
    for (U I = 0; I < (1U << ns); I++) {
      base.push_back(sum);
      sum += hits[num(I)];
    }
    tab.assign(sum, LLONG_MIN);
  }
  // First-row expansion with memoization at equal-sized masks.
  L det(U I, U J) {
    L &d = tab[base[I] + offset[J]];
    if (d != LLONG_MIN)
      return d;
    if (!I)
      return d = 1;
    int sg = 1, i = idx(I);
    d = 0;
    for (U jj = J; jj; jj ^= low(jj)) {
      int j = idx(jj);
      if (W[i][j])
        d += sg * W[i][j] * det(I ^ low(I), J ^ low(jj));
      sg = -sg;
    }
    return d;
  }
  // Forward lexicographic cost. Locate the earliest possible
  // exchange with a preceding interior row. For a shortened side
  // subtract the diagonal's contribution by its cofactor.
  bool high(U I, U J, L D, U x, bool alter) {
    for (U jj = I & (x - 1); jj; jj ^= low(jj)) {
      U ii = I ^ low(jj) ^ x;
      L v = det(ii, J);
      if (alter) {
        assert(J & x);
        L y = det(ii ^ x, J ^ x);
        if ((num(ii & (x - 1)) + num(J & (x - 1))) & 1)
          v += y;
        else
          v -= y;
      }
      if (v)
        return ((D < 0) ^ (v < 0)) != ((num(jj) - 1) & 1);
    }
    return true;
  }

  const Mat &get(int h, Z key) {
    auto &c = cache[h];
    auto [it, inserted] = c.try_emplace(key);
    if (inserted) {
      int a = h ? n / 2 : 0, b = h ? n : n / 2;
      Mat &m = it->second;
      m = step[a][key & 511];
      for (int j = a + 1; j < b; j++)
        m = m * step[j][(key >> (9 * (j - a))) & 511];
    }
    return it->second;
  }
  using Key = __uint128_t;
  Z prod(Key key) {
    Z mask = (Z(1) << (9 * (n / 2))) - 1;
    auto &a = get(0, Z(key) & mask), &b = get(1, Z(key >> (9 * (n / 2))));
    Z ans = 0;
    for (int i = 0; i < 8; i++)
      for (int j = 0; j < 8; j++)
        ans += a.a[i][j] * b.a[j][i];
    return ans;
  }
  long long cnt = 0;
  Z combine(int i, Key X, Key Y) {
    if (i == n) {
      Z a = prod(X);
      return a ? a * prod(Y) : 0;
    }
    Z z = 0;
    for (auto t : options[i])
      z += t.sign *
           combine(i + 1, X | (Key(t.x) << (9 * i)), Y | (Key(t.y) << (9 * i)));
    return z;
  }
  // Solve one sign chamber, allowing original or copied columns.
  Z solve(U I, U J) {
    L D = det(I, J);
    if (!D)
      return 0;
    U pos = 0, neg = 0;
    int a = 0;
    for (U jj = J; jj; jj ^= low(jj), a++) {
      int b = 0;
      for (U ii = I; ii; ii ^= low(ii), b++) {
        L d = det(I ^ low(ii), J ^ low(jj));
        if (!d)
          continue;
        (((D < 0) ^ (d < 0)) == ((a + b) & 1) ? pos : neg) |= low(jj);
        break;
      }
    }
    cnt++;
    for (int i = 0; i < n; i++) {
      U x = 1U << i, f = alt[i] < 0 ? 0 : 1U << alt[i];
      if (((f & neg) && (x & neg)) || ((f & pos) && (x & pos)))
        return 0;
      int cx = (f | x) & neg ? 0 : 2;
      int cy = (f | x) & pos ? 0 : 1;
      auto &opts = options[i];
      opts.clear();
      auto add = [&](int rx, int sx, int ry, int sy, int sign = 1) {
        auto push = [&](int a, int b, int h, int sg) {
          int kx = code(cx, rx, sx, a, h), ky = code(cy, ry, sy, b, h);
          if (useful[i][kx] && useful[i][ky])
            opts.push_back({kx, ky, sign * sg});
        };
        if (ar[i] < 0) {
          push(0, 0, 1, 1);
          return;
        }
        U y = 1u << ar[i];
        if (!(y & I))
          push(0, 0, 1, 1);
        int a = y & I ? 1 : high(I, J, D, y, false) ? 2 : 0;
        int b = 2 - a;
        push(a, b, 1, 1 - ds[i]);
        push(a, b, 2, ds[i] - 1);
      };

      // Interior rows force matching labels for tight slots.
      // Outside I, a changed diagonal can affect the endpoint sign.
      if (x & I) {
        int sx = (f & neg) ? 2 : (x & neg) ? 1 : 3;
        int sy = (f & pos) ? 2 : (x & pos) ? 1 : 3;
        add(1, sx, 1, sy);
      } else {
        bool h = high(I, J, D, x, false);
        bool h2 = f && (J & x) ? high(I, J, D, x, true) : h;
        if (h == h2) {
          add(h ? 2 : 0, 3, h ? 0 : 2, 3);
        } else {
          for (int k : {1, 2}) {
            bool high = k == 1 ? h : h2;
            add(high ? 2 : 0, neg & x ? k : 3, high ? 0 : 2, pos & x ? k : 3);
          }
        }
        // The two unsplit alternatives and the vanished row.
        if (f) {
          add(0, 4, 2, 3);
          add(2, 3, 0, 4);
          add(0, 4, 0, 4, -1);
        }
      }
      if (opts.empty())
        return 0;
    }
    for (auto &cs : cache)
      if (cs.size() > 120000)
        cs.clear();
    return abs(D) * combine(0, 0, 0);
  }
  Z work() {
    Z val = 0;
    vector<vector<U>> groups(ns + 1);
    for (U J = 0; J < (1U << m); J++)
      if (num(J) <= ns)
        groups[num(J)].push_back(J);
    for (U I = 0; I < (1u << ns); I++) {
      U invalid = 0;
      for (int j = n; j < m; j++)
        if (!(I >> col[j] & 1))
          invalid |= 1u << j;
      for (U J : groups[num(I)])
        if (!(invalid & J))
          val += solve(I, J);
    }
    return val;
  }
};

int main() {
  const int inputs[][5] = {{97, 18, 5, 7, 20},
                           {97, 37, 8, 5, 90},
                           {103, 16, 6, 7, 32},
                           {103, 19, 11, 3, 1160},
                           {107, 23, 5, 8, 10}};
  cout << "n,t,length,s,selected_mask,minors,bound\n";
  for (auto &[n, t, l, s, mask] : inputs) {
    auto p = make_unique<Calc>();
    p->n = l;
    p->sel = mask;
    for (int i = 0; i < l + 4; i++)
      p->H[i] = i * s / l;
    p->init();
    auto ans = p->work();
    cout << n << "," << t << "," << l << "," << s << "," << mask << ","
         << p->cnt << "," << ans << endl;
  }
}
