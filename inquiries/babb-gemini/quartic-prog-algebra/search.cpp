// Heuristic search for direct APN counterexamples. Use verify.py
// to validate the resulting witnesses independently of this code.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <numeric>
#include <queue>
#include <random>
#include <stdexcept>
#include <unordered_map>
#include <vector>
using U = __uint128_t;
using V = uint64_t;
using namespace std;
#ifndef DEG
#define DEG 89
#define TAIL 105
#endif
const int n = DEG;
const U mask = (U(1) << n) - 1;
inline U cl(V x, V y) {
  return U(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0));
}
inline U reduce(U lo, U hi) {
  U h = (hi << (128 - n)) ^ (lo >> n);
  U a = cl(V(h), TAIL) ^ (cl(V(h >> 64), TAIL) << 64) ^ (lo & mask);
  return (a & mask) ^ cl(V(a >> n), TAIL);
}
inline U mul(U x, U y) {
  auto a = __m128i(x), b = __m128i(y);
  U t = U(_mm_clmulepi64_si128(a, b, 0x10) ^ _mm_clmulepi64_si128(a, b, 0x01));
  return reduce(U(_mm_clmulepi64_si128(a, b, 0)) ^ (t << 64),
                U(_mm_clmulepi64_si128(a, b, 0x11)) ^ (t >> 64));
}
inline U sq(U x) { return reduce(cl(V(x), V(x)), cl(V(x >> 64), V(x >> 64))); }
inline U fro(U x, int i) {
  for (i = (i % n + n) % n; i > 0; --i)
    x = sq(x);
  return x;
}
inline U inv(U x) {
  assert(x);
  U y = x;
  for (int i = 2; i < n; i++)
    y = mul(sq(y), x);
  return sq(y);
}
void show(U x, ostream &out = cerr) {
  if (x > 15)
    show(x >> 4, out);
  out << "0123456789abcdef"[x & 15];
}
chrono::steady_clock::time_point beg = chrono::steady_clock::now();
double sec() {
  return chrono::duration<double>(chrono::steady_clock::now() - beg).count();
}

// A field element uses one bit per polynomial coefficient. The low eight
// bits of the modulus are TAIL. Two folds reduce every product in range.
static_assert(64 < n && n <= 113 && 1 < TAIL && TAIL < 256);
#ifdef NDEBUG
#error "This search requires assertions."
#endif

// K[] denotes the coefficients of H in the paper, f[] those of P,
// a[] those of B, t0 the exponent of rho and t the exponent of sigma.
struct Param {
  int l, t, t0, s, af, ff;
  U z;
  U Z[100], L[3], K[3], a[80] = {}, f[80] = {}, C;
  inline U add(U x) const {
    return mul(x, K[0]) ^ mul(fro(x, t0), K[1]) ^ mul(fro(x, 2 * t0), K[2]);
  }
  inline U der(U x) const {
    U y = 1, w = 1;
    for (int j = 0; j < 4; j++) {
      U v = fro(x, j * t);
      y = mul(y, v);
      w = mul(w, v ^ 1);
    }
    return y ^ w;
  }
  inline U Q(U x) const { return der(x) ^ der(x ^ z); }
  inline U output(U x) const {
    U F = 0;
    for (int j = 0; j <= ff; j++)
      F ^= mul(f[j], fro(x, j * t0));
    U b = mul(F, fro(F, t)) ^ C;
    for (int j = 0; j <= af; j++)
      b ^= mul(a[j], fro(x, j * t0));
    return b;
  }
  // Formal right division in the skew polynomial ring. M is scratch.
  void right(U *out, U *M, int d) {
    for (int j = d; j >= 0; j--) {
      out[j] = mul(M[j + 2], inv(fro(K[2], j * t0)));
      for (int i = 0; i < 3; i++)
        M[j + i] ^= mul(out[j], fro(K[i], j * t0));
    }
    for (int j = 0; j <= d + 2; j++)
      assert(!M[j]);
  }
  void prepare(int length, U h, int gap = 1) {
    l = length;
    z = h;
    s = gap;
    t0 = 1;
    while (t0 * l % n != 1)
      t0++;
    t = t0 * s % n;
    for (int j = 0; j < 4; j++)
      Z[j] = fro(z, t * j);
    L[0] = Z[1] ^ Z[2];
    L[1] = Z[0] ^ Z[2];
    L[2] = Z[0] ^ Z[1];
    K[0] = fro(z, t0) ^ fro(z, 2 * t0);
    K[1] = z ^ fro(z, 2 * t0);
    K[2] = z ^ fro(z, t0);
    C = mul(Q(0), L[0]);
    U M[100] = {};
    ff = 2 * s - 2;
    af = max(3 * s, l + 2 * s) - 2;
    for (int i = 0; i < 3; i++)
      M[s * i] = L[i];
    right(f, M, ff);
    for (int i = 0; i < 4; i++)
      for (int j = 0; j < 4; j++)
        if (j != i) {
          M[s * i] ^= mul(L[0], Z[j]);
          for (int k = j + 1; k < 4; k++)
            if (k != i)
              M[s * i] ^= mul(L[0], mul(Z[j], Z[k]));
        }
    M[l + s] ^= mul(L[1], fro(L[0], t));
    M[l + 2 * s] ^= mul(L[2], fro(L[1], t));
    right(a, M, af);
    for (U x : {U(2), U(31), U(123456789), U(123) << 65}) {
      U v = add(x);
      assert(output(v) == mul(L[0], Q(x)));
    }
    cerr << "prepared length " << l << " s " << s << " t " << t << " z ";
    show(z);
    cerr << "\n";
  }
};

// A packed monomial has sixteen four-bit or twelve five-bit exponents.
// Leading-monomial divisibility and lcm compare all lanes together.
using M = uint64_t;
#ifndef PACKED_BITS
#define PACKED_BITS 4
#endif
constexpr int lanes = PACKED_BITS;
static_assert(lanes == 4 || lanes == 5);
constexpr M maxexp = (M(1) << lanes) - 1;
constexpr M high = lanes == 4 ? 0x8888888888888888ull : 0x0842108421084210ull;
inline M X(int i) { return 1ULL << (lanes * i); }
inline bool isDivisor(M a, M b) {
  const M h = high;
  return !((((((b | h) - (a & ~h)) ^ ~M(0)) & ~(a ^ b)) | (a & ~b)) & h);
}
inline M lcmM(M a, M b) {
  M c = a ^ b;
  const M h = high;
  M t = (((((b | h) - (a & ~h)) ^ ~M(0)) & ~c) | (a & ~b)) & h;
  t |= t >> 1;
  t |= t >> 2;
  if constexpr (lanes == 5)
    t |= (t & h) >> 4;
  return b ^ (t & c);
}
struct Poly {
  M lead;
  vector<pair<M, U>> terms;
};
struct Pair {
  M l;
  V w;
  int a, b;
  bool operator<(const Pair &x) const { return w == x.w ? l > x.l : w > x.w; }
};
// Accumulate unreduced products, then fold the two halves only once.
struct Accum {
  __m128i lo = {}, hi = {};
  inline void inc(__m128i x, __m128i y) {
    auto a = _mm_clmulepi64_si128(x, y, 0),
         b = _mm_clmulepi64_si128(x, y, 0x11),
         r = _mm_clmulepi64_si128(x, y, 0x01) ^
             _mm_clmulepi64_si128(x, y, 0x10);
    lo ^= a ^ _mm_slli_si128(r, 8);
    hi ^= b ^ _mm_srli_si128(r, 8);
  }
  inline U pop() {
    __m128i a = lo, b = hi;
    lo = hi = __m128i{};
    return reduce(U(a), U(b));
  }
};
struct GB : Param {
  V W[16] = {};
  inline V weight(M m) const {
    V s = 0;
    while (m) {
      int j = countr_zero(m) / lanes;
      s += W[j] * ((m >> (lanes * j)) & maxexp);
      m &= ~(maxexp << (lanes * j));
    }
    return s;
  }
  vector<Poly> A;
  priority_queue<Pair> pairs;
  vector<int> minimal;
  long long reductions = 0;
  int divisor(M m) {
    for (int j : minimal)
      if (isDivisor(A[j].lead, m))
        return j;
    return -1;
  }

  // One cached rewrite for each encountered reducible monomial.
  struct Node {
    int last = 0, has = 0;
    vector<int> cols;
    vector<U> coef;
  };
  vector<Node> store;
  vector<M> codes;
  unordered_map<M, int> ids;
  vector<Accum> val;
  int top = -1;
  // Monomial IDs are sorted by increasing integral weight. The limit is
  // a search parameter and is checked on every insertion.
  void setup() {
    const V lim =
        V(1e14 * (lanes == 4 ? min(14.94, 0.67 * l + 2.7 + 2 * (s - 1))
                             : min(23.94, 0.67 * l + 3.5 + 3 * (s - 1))));
    vector<pair<V, M>> t;
    auto visit = [&](auto &&self, int j, V w, M m) -> void {
      if (j == l) {
        t.emplace_back(w, m);
        return;
      }
      while (w <= lim) {
        self(self, j + 1, w, m);
        w += W[j];
        m += X(j);
      }
    };
    visit(visit, 0, 0, 0);
    sort(t.begin(), t.end());
    ids.reserve(t.size() * 2);
    for (auto [w, m] : t) {
      ids[m] = codes.size();
      codes.push_back(m);
    }
    store.resize(t.size());
    val.resize(t.size());
    cerr << "setup " << t.size() << "\n";
  }
  inline int indexOf(M m) {
    auto it = ids.find(m);
    if (it == ids.end())
      throw runtime_error("trial exceeded the monomial budget");
    return it->second;
  }
  inline void include(M m, U h) {
    int id = indexOf(m);
    val[id].lo ^= __m128i(h);
    top = max(top, id);
  }
  void append(const Poly &g, M mulBy, U h) {
    for (auto [m, v] : g.terms)
      include(m + mulBy, mul(h, v));
  }
  bool reduceMon(int id, U h) {
    auto &node = store[id];
    M code = codes[id];
    if (!node.has) {
      for (int j = node.last; j < (int)A.size(); j++)
        if (isDivisor(A[j].lead, code)) {
          auto &g = A[j];
          M b = code - g.lead;
          node.cols.reserve(g.terms.size());
          node.coef.reserve(g.terms.size());
          for (auto [m, v] : g.terms) {
            int q = indexOf(m + b);
            assert(q < id);
            node.cols.push_back(q);
            node.coef.push_back(v);
          }
          node.has = 1;
          break;
        }
      node.last = A.size();
    }
    if (!node.has)
      return false;
    reductions++;
    auto *__restrict y = val.data();
    const auto *__restrict a = node.coef.data();
    const auto *__restrict j = node.cols.data();
    int e = node.coef.size();
    for (int k = 0; k < e; k++)
      y[j[k]].inc(__m128i(h), __m128i(a[k]));
    return true;
  }
  // Reduce the pending polynomial, normalize its leading coefficient
  // and schedule a selection of new pairs. Completeness is unnecessary.
  bool add() {
    Poly b;
    U f = 0;
    while (top >= 0) {
      int id = top--;
      M m = codes[id];
      U h = val[id].pop();
      if (!h)
        continue;
      if (reduceMon(id, h)) {
      } else if (!f) {
        b.lead = m;
        f = inv(h);
      } else
        b.terms.emplace_back(m, mul(f, h));
    }

    if (!f)
      return false;
    int j = A.size();
    A.push_back(move(b));
    M u = A[j].lead;
    vector<pair<M, int>> opts;
    for (int i : minimal)
      opts.emplace_back(lcmM(u, A[i].lead), i);
    sort(opts.begin(), opts.end(),
         [&](auto &a, auto &b) { return weight(a.first) < weight(b.first); });
    vector<M> used;
    for (auto [lcm, i] : opts) {
      if (any_of(used.begin(), used.end(),
                 [&](M m) { return isDivisor(m, lcm); }))
        continue;
      used.push_back(lcm);
      if (lcm != A[i].lead + u)
        pairs.push(Pair{lcm, weight(lcm), i, j});
    }
    erase_if(minimal, [&](int i) { return isDivisor(u, A[i].lead); });
    minimal.insert(minimal.begin(), j);
    return true;
  }
  void init() {
    for (int i = 0; i < l; i++)
      W[i] = V(1e14 * pow(2., double(i) / l) + .5);
    setup();
    for (int i = 0; i < l; i++) {
      auto va = [&](int j) { return X((i + j) % l) << ((i + j) / l); };
      for (int j = 0; j <= ff; j++)
        for (int k = 0; k <= ff; k++)
          include(va(j) + va(k + s),
                  mul(fro(f[j], i * t0), fro(f[k], (i + s) * t0)));
      for (int j = 0; j <= af; j++)
        include(va(j), fro(a[j], t0 * i));
      include(0, fro(C, t0 * i));
      bool ok = add();
      assert(ok);
    }
  }
  // Univariate arithmetic uses coefficients in ascending degree.
  using APoly = vector<U>;
  void scale(APoly &p) {
    while (!p.empty() && !p.back())
      p.pop_back();
    if (!p.empty() && p.back() != 1) {
      U f = inv(p.back());
      for (U &x : p)
        x = mul(f, x);
    }
  }
  void mod(APoly &a, const APoly &b) {
    while (a.size() >= b.size()) {
      U x = a.back();
      a.pop_back();
      if (!x)
        continue;
      auto u = a.data() + (a.size() + 1 - b.size());
      for (int i = 0; i < (int)b.size() - 1; i++)
        u[i] ^= mul(b[i], x);
    }
  }
  APoly gcdp(APoly a, APoly b) {
    scale(b);
    while (!b.empty()) {
      mod(a, b);
      scale(a);
      swap(a, b);
    }
    return a;
  }
  APoly square(const APoly &a, const APoly &b) {
    APoly r(a.size() * 2);
    for (int j = 0; j < (int)a.size(); j++)
      r[2 * j] = sq(a[j]);
    mod(r, b);
    return r;
  }
  APoly BM(const APoly &s) {
    APoly c(1, 1), b(1, 1);
    int len = 0, l = 1;
    U old = 1;
    for (int i = 0; i < (int)s.size(); i++) {
      U d = s[i];
      for (int j = 1; j <= len; j++)
        d ^= mul(c[j], s[i - j]);
      if (!d) {
        l++;
        continue;
      }
      U h = mul(d, old);
      APoly y = c;
      if (c.size() < l + b.size())
        c.resize(l + b.size());
      for (int j = 0; j < (int)b.size(); j++)
        c[l + j] ^= mul(h, b[j]);
      if (2 * len > i)
        l++;
      else {
        len = i + 1 - len;
        old = inv(d);
        b = move(y);
        l = 1;
      }
    }
    assert((int)c.size() == len + 1);
    reverse(c.begin(), c.end());
    return c;
  }
  // Split the squarefree field part by absolute traces. Test each
  // candidate in the quotient equation, solve H(x)=u, and recheck Q.
  bool root(const APoly &p, int i = 0) {
    if (p.size() < 2)
      return false;
    if (p.size() == 2) {
      U u = p[0];
      cerr << "root ";
      show(u);
      U b = output(u);
      if (b) {
        cerr << " not conjugate\n";
        return false;
      }
      U rows[128] = {}, cols[128] = {};
      for (int k = 0; k < n; k++) {
        U x = U(1) << k, v = Param::add(x);
        for (int j = 0; j < n; j++)
          if (v >> j & 1) {
            if (!rows[j]) {
              rows[j] = v;
              cols[j] = x;
              break;
            }
            x ^= cols[j];
            v ^= rows[j];
          }
      }
      U x = 0;
      for (int j = 0; j < n; j++)
        if (u >> j & 1) {
          x ^= cols[j];
          u ^= rows[j];
        }
      if (u) {
        cerr << " not-image\n";
        return false;
      }
      if (Q(x) != 0)
        throw runtime_error("failed final derivative test");
      cerr << " found\n";
      cout << n << "," << min(t, n - t) << "," << TAIL << ",";
      show(x, cout);
      cout << ",";
      show(x ^ z, cout);
      cout << endl;
      return true;
    }
    assert(i < n);
    APoly a(p.size() - 1);
    a[1] = U(1) << i;
    auto y = a;
    for (int j = 1; j < n; j++) {
      y = square(y, p);
      for (int k = 0; k < (int)y.size(); k++)
        a[k] ^= y[k];
    }
    auto q = gcdp(p, a);
    if (q.size() == 1 || q.size() == p.size())
      return root(p, i + 1);
    if (root(q, i + 1))
      return true;
    a[0] ^= 1;
    return root(gcdp(p, a), i + 1);
  }
  // The preliminary call counts surviving monomials only. The final
  // call constructs the multiplication matrix and samples its recurrence.
  int staircase(bool finish = false) {
    for (int j = 0; j < l; j++)
      if (divisor(maxexp * X(j)) < 0)
        return 0;
    vector<M> base = {0};
    unordered_map<M, int> idx;
    idx[0] = 0;
    for (int i = 0; i < (int)base.size(); i++) {
      M m = base[i];
      for (int j = 0; j < l; j++) {
        M r = m + X(j);
        if (!idx.contains(r) && divisor(r) < 0) {
          idx[r] = base.size();
          base.push_back(r);
        }
      }
      if (base.size() > 20000)
        return 20001;
    }
    int dim = base.size();
    if (!finish)
      return dim;
    cerr << "staircase " << dim << " time " << sec() << "\n";
    vector<vector<pair<int, U>>> L(dim);
    int nz = 0;
    for (int i = 0; i < dim; i++) {
      include(base[i] + 1, 1);
      while (top >= 0) {
        int id = top--;
        M m = codes[id];
        U h = val[id].pop();
        if (!h)
          continue;
        if (reduceMon(id, h)) {
        } else {
          assert(idx.contains(m));
          L[i].emplace_back(idx[m], h);
          nz++;
        }
      }
    }
    cerr << "matrix nz " << nz << " time " << sec() << "\n";
    mt19937_64 rng(275);
    APoly vec(dim), out(dim), seq(2 * dim + 2);
    for (auto &v : vec)
      v = rng();
    for (int w = 0; w < (int)seq.size(); w++) {
      seq[w] = vec[0];
      for (int i = 0; i < dim; i++) {
        U a = 0;
        __m128i lo = {}, hi = {}, mid = {};
        for (auto &[j, h] : L[i]) {
          __m128i x = __m128i(h), y = __m128i(vec[j]);
          lo ^= _mm_clmulepi64_si128(x, y, 0);
          hi ^= _mm_clmulepi64_si128(x, y, 0x11);
          mid ^= _mm_clmulepi64_si128(x, y, 0x10) ^
                 _mm_clmulepi64_si128(x, y, 0x01);
        }
        a = reduce(U(lo) ^ (U(mid) << 64), U(hi) ^ (U(mid) >> 64));
        out[i] = a;
      }
      swap(vec, out);
    }
    auto p = BM(seq);
    cerr << "minimal poly " << p.size() - 1 << " time " << sec() << "\n";
    APoly s = {0, 1};
    for (int j = 0; j < n; j++)
      s = square(s, p);
    s.resize(max(2, int(s.size())));
    s[1] ^= 1;
    auto q = gcdp(p, s);
    cerr << "field roots " << q.size() - 1 << " time " << sec() << "\n";
    return root(q) ? -1 : 0;
  }

  bool run() {
    init();
    long long processed = 0;
    while (!pairs.empty()) {
      auto [m, w, i, j] = pairs.top();
      pairs.pop();
      processed++;
      if (processed % 40 == 1) {
        int d = staircase();
        if (d) {
          cerr << "prelim " << d << " ";
          if (d < (((lanes == 5 || l >= 14) ? 1800 : 1000)
                   << max(0, l + 2 * s - 13)))
            break;
        }
      }
      if (processed % 100 == 1)
        cerr << "basis " << A.size() << "/" << minimal.size() << " queue "
             << pairs.size() << " w " << w / 1e14 << " nodes " << store.size()
             << " red " << reductions << " time " << sec() << "\n";
      if (any_of(minimal.begin(), minimal.end(), [&](int q) {
            return q > j && isDivisor(A[q].lead, m) &&
                   lcmM(A[i].lead, A[q].lead) != m &&
                   lcmM(A[j].lead, A[q].lead) != m;
          }))
        continue;
      if (!ids.contains(m))
        throw runtime_error("pair exceeded the monomial budget");
      append(A[i], m - A[i].lead, 1);
      append(A[j], m - A[j].lead, 1);
      add();
    }
    cerr << "final basis " << A.size() << "/" << minimal.size() << " time "
         << sec() << "\n";
    return staircase(true) == -1;
  }
};
int main(int argc, char **argv) {
  if (argc != 4) {
    cerr << "usage: search ELL Z S\n";
    return 2;
  }
  const int ell = stoi(argv[1]), z = stoi(argv[2]), s = stoi(argv[3]);
  if (ell < 4 || ell > 64 / lanes || s < 1 || s > ell ||
      s > (lanes == 5 ? 5 : 2) || z < 2 || gcd(n, ell) != 1 || gcd(n, s) != 1)
    throw invalid_argument("unsupported parameters");
  GB g;
  g.prepare(ell, z, s);
  return g.run() ? 0 : 1;
}
