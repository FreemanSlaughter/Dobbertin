// Incidence search in the skew quotient of Babb and Gemini.
// Derived from efef9c3:inquiries/babb-gemini/quartic-prog-algebra/search.cpp.
// Uses semilinear translates, bounded staircases and packed matrix rows.
// This optional computation never certifies the absence of a solution.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <random>
#include <stdexcept>
#include <string>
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
static_assert(64 < n && n <= 127 && 1 < TAIL && TAIL < 256);
static_assert(n + bit_width(unsigned(TAIL)) <= 129);
U trace(U x) {
  U y = x;
  for (int i = 1; i < n; i++)
    y = sq(y) ^ x;
  assert(y <= 1);
  return y;
}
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
    for (U x : {U(2), U(31), U(123456789), (U(123) << 65) & mask}) {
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
  string learn, replay;
  bool reading = false;
  int cap;
  bool translates = true;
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
    int last = 0, row = -1;
    vector<int> cols;
  };
  vector<vector<U>> coeff;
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
    if (node.row < 0) {
      for (int j = node.last; j < (int)A.size(); j++)
        if (isDivisor(A[j].lead, code)) {
          auto &g = A[j];
          M b = code - g.lead;
          node.cols.reserve(g.terms.size());
          for (auto [m, v] : g.terms) {
            int q = indexOf(m + b);
            assert(q < id);
            node.cols.push_back(q);
          }
          node.row = j;
          break;
        }
      node.last = A.size();
    }
    if (node.row < 0)
      return false;
    reductions++;
    auto *__restrict y = val.data();
    const auto *__restrict a = coeff[node.row].data();
    const auto *__restrict j = node.cols.data();
    int e = node.cols.size();
    for (int k = 0; k < e; k++)
      y[j[k]].inc(__m128i(h), __m128i(a[k]));
    return true;
  }
  // Reduce the pending polynomial, normalize its leading coefficient
  // and schedule a selection of new pairs. Completeness is unnecessary.
  bool add(int *index = nullptr) {
    Poly b;
    U f = 0;
    while (top >= 0) {
      int id = top--;
      M m = codes[id];
      U h = val[id].pop();
      if (!h)
        continue;
      if (reduceMon(id, h))
        continue;
      if (!f) {
        b.lead = m;
        f = inv(h);
      } else
        b.terms.emplace_back(m, mul(f, h));
    }

    if (!f)
      return false;
    int j = A.size();
    if (index)
      *index = j;
    vector<U> values;
    values.reserve(b.terms.size());
    for (auto &t : b.terms)
      values.push_back(t.second);
    coeff.push_back(move(values));
    A.push_back(move(b));
    M u = A[j].lead;
    if (reading) {
      erase_if(minimal, [&](int i) { return isDivisor(u, A[i].lead); });
      minimal.insert(minimal.begin(), j);
      return true;
    }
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
  // The power rho shifts to the next variable and squares at the wrap.
  // It takes any valid relation to another one. The translate has the
  // predicted leading term only if all its terms fit the staircase budget.
  M shift(M b) const {
    return ((b & (X(l - 1) - 1)) << lanes) | ((b >> (lanes * (l - 1))) << 1);
  }
  void orbit(int j) {
    if (!translates)
      return;
    for (int k = 1; k < l; ++k) {
      if ((A[j].lead >> (lanes * (l - 1))) * 2 > maxexp)
        break;
      M newlead = shift(A[j].lead);
      if (!ids.contains(newlead) || divisor(newlead) >= 0)
        break;
      include(newlead, 1);
      for (auto [m, v] : A[j].terms) {
        assert((m >> (lanes * (l - 1))) * 2 <= maxexp);
        include(shift(m), fro(v, t0));
      }
      int next;
      if (!add(&next))
        break;
      j = next;
    }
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
      U r = z ^ fro(z, t0);
      U step = mul(u, inv(mul(r, fro(r, t0))));
      const bool image = !(trace(step) | trace(mul(fro(z, t0), step)));
      U rows[128] = {}, cols[128] = {};
      int rank = 0;
      for (int k = 0; k < n; k++) {
        U x = U(1) << k, v = Param::add(x);
        for (int j = 0; j < n; j++)
          if (v >> j & 1) {
            if (!rows[j]) {
              ++rank;
              rows[j] = v;
              cols[j] = x;
              break;
            }
            x ^= cols[j];
            v ^= rows[j];
          }
      }
      assert(rank == n - 2);
      U target = u, x = 0;
      for (int j = 0; j < n; j++)
        if (u >> j & 1) {
          x ^= cols[j];
          u ^= rows[j];
        }
      assert(image == !u);
      if (u) {
        cerr << " not-image\n";
        return false;
      }
      if (Param::add(x) != target || Q(x) != 0)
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
  // Packed polynomial coefficients in two independent 128-bit lanes.
  static inline U dot(const U *a, const U *b, int count) {
    __m128i lo = {}, mid = {}, hi = {};
#if defined(__VPCLMULQDQ__) && defined(__AVX2__)
    __m256i v0 = {}, v1 = {}, v2 = {};
    for (int j = 0; j < count; j += 2) {
      auto x = _mm256_loadu_si256((const __m256i *)(a + j));
      auto y = _mm256_loadu_si256((const __m256i *)(b + j));
      v0 ^= _mm256_clmulepi64_epi128(x, y, 0);
      v2 ^= _mm256_clmulepi64_epi128(x, y, 17);
      v1 ^= _mm256_clmulepi64_epi128(x, y, 1) ^
            _mm256_clmulepi64_epi128(x, y, 16);
    }
    auto fold = [](__m256i x) {
      return _mm256_castsi256_si128(x) ^ _mm256_extracti128_si256(x, 1);
    };
    lo = fold(v0);
    mid = fold(v1);
    hi = fold(v2);
#else
    for (int j = 0; j < count; ++j) {
      __m128i x = __m128i(a[j]), y = __m128i(b[j]);
      lo ^= _mm_clmulepi64_si128(x, y, 0);
      hi ^= _mm_clmulepi64_si128(x, y, 17);
      mid ^= _mm_clmulepi64_si128(x, y, 1) ^ _mm_clmulepi64_si128(x, y, 16);
    }
#endif
    return reduce(U(lo) ^ (U(mid) << 64), U(hi) ^ (U(mid) >> 64));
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
      if (int(base.size()) > cap)
        return cap + 1;
    }
    int dim = base.size();
    V maxw = 0;
    for (M m : base)
      maxw = max(maxw, weight(m) + W[0]);
    if (maxw > maxexp * W[0])
      return cap + 1;
    if (!finish)
      return dim;
    cerr << "highest product " << maxw / 1e14 << "\n";
    cerr << "staircase " << dim << " time " << sec() << "\n";
    // Put the basis in increasing order of weight. Each nontrivial
    // row can only meet an initial segment of these columns. Use dense
    // aligned prefixes for long rows and store singletons separately.
    sort(base.begin(), base.end(),
         [&](M a, M b) { return weight(a) < weight(b); });
    for (int i = 0; i < dim; ++i)
      idx[base[i]] = i;
    vector<pair<int, int>> copies;
    struct Row {
      int out;
      vector<U> entries;
    };
    vector<Row> L;
    long long nz = 0, slots = 0;
    for (int i = 0; i < dim; i++) {
      M prod = base[i] + 1;
      if (idx.contains(prod)) {
        copies.emplace_back(i, idx.at(prod));
        ++nz;
        continue;
      }
      // A finite partial staircase may extend beyond the dense prefix.
      // Reduce any such border terms separately in descending weight.
      vector<U> row;
      map<pair<V, M>, U> tail;
      auto push = [&](M m, U c) {
        if (ids.contains(m))
          include(m, c);
        else
          tail[{weight(m), m}] ^= c;
      };
      push(prod, 1);
      while (!tail.empty()) {
        auto entry = tail.extract(prev(tail.end()));
        U c = entry.mapped();
        if (!c)
          continue;
        M m = entry.key().second;
        if (idx.contains(m)) {
          int pos = idx.at(m);
          if (row.empty())
            row.resize((pos + 2) & ~1);
          row.at(pos) ^= c;
          ++nz;
        } else {
          int j = 0;
          while (j < int(A.size()) && !isDivisor(A[j].lead, m))
            ++j;
          if (j == int(A.size()))
            throw runtime_error("border outside basis");
          for (const auto &[a, v] : A[j].terms) {
            auto r = m - A[j].lead + a;
            assert(weight(r) < weight(m));
            push(r, mul(v, c));
          }
        }
      }
      while (top >= 0) {
        int id = top--;
        U h = val[id].pop();
        if (!h || reduceMon(id, h))
          continue;
        int pos = idx.at(codes[id]);
        if (row.empty())
          row.resize((pos + 2) & ~1);
        row.at(pos) = h;
        ++nz;
      }
      slots += row.size();
      L.push_back(Row{i, move(row)});
    }
    // Nothing from the multivariate elimination is needed below.
    store = {};
    A = {};
    coeff = {};
    val = {};
    codes = {};
    ids.clear();
    pairs = {};
    cerr << "matrix nz " << nz << " slots " << slots << " rows " << L.size()
         << " time " << sec() << "\n";
    mt19937_64 rng(275);
    APoly vec(dim + 1), out(dim + 1), seq(2 * dim + 2);
    for (int j = 0; j < dim; j++)
      vec[j] = rng();
    for (int w = 0; w < (int)seq.size(); w++) {
      seq[w] = vec[0];
      for (auto [i, j] : copies)
        out[i] = vec[j];
      for (const auto &r : L) {
        out[r.out] = dot(r.entries.data(), vec.data(), int(r.entries.size()));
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
    reading = !replay.empty();
    init();
    if (reading) {
      ifstream file(replay);
      int len, gap, shift, mode;
      if (!(file >> len >> gap >> shift >> mode) || len != l || gap != s ||
          shift != int(translates) || mode != lanes)
        throw runtime_error("inconsistent schedule");
      int start, end, i, j;
      M m, u;
      while (file >> start && start >= 0) {
        if (!(file >> i >> j >> m >> end >> u) || start != int(A.size()) ||
            i < 0 || j < 0 || i >= start || j >= start ||
            lcmM(A[i].lead, A[j].lead) != m)
          throw runtime_error("unusable pair");
        append(A[i], m - A[i].lead, 1);
        append(A[j], m - A[j].lead, 1);
        int cur;
        if (!add(&cur))
          throw runtime_error("missing pivot");
        orbit(cur);
        if (int(A.size()) != end || A.back().lead != u)
          throw runtime_error("schedule diverged");
        if (int(A.size()) % 300 == 1)
          cerr << "replayed " << A.size() << " time " << sec() << "\n";
      }
      int dim = staircase();
      if (!file || start != -1 || !dim || dim > cap)
        throw runtime_error("incomplete schedule");
      return staircase(true) == -1;
    }
    ofstream file;
    if (!learn.empty()) {
      file.open(learn);
      if (!file)
        throw runtime_error("schedule path");
      file << l << " " << s << " " << int(translates) << " " << lanes << "\n";
    }
    long long processed = 0;
    while (!pairs.empty()) {
      auto [m, w, i, j] = pairs.top();
      pairs.pop();
      processed++;
      if (processed % 120 == 1) {
        int d = staircase();
        if (d) {
          cerr << "prelim " << d << " ";
          if (d <= cap)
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
      int current;
      if (add(&current)) {
        orbit(current);
        if (!learn.empty())
          file << current << " " << i << " " << j << " " << m << " " << A.size()
               << " " << A.back().lead << "\n";
      }
    }
    cerr << "final basis " << A.size() << "/" << minimal.size() << " time "
         << sec() << "\n";
    int dim = staircase();
    if (!dim || dim > cap)
      throw runtime_error("no usable staircase");
    if (!learn.empty()) {
      file << "-1\n";
      file.close();
      if (!file)
        throw runtime_error("failed to write schedule");
    }
    return staircase(true) == -1;
  }
};
// Scalar reference product and independent packed-lane comparisons.
U reference(U x, U y) {
  U a = 0;
  while (y) {
    if (y & 1)
      a ^= x;
    x <<= 1;
    if (x >> n)
      x ^= (U(1) << n) | TAIL;
    y >>= 1;
  }
  return a;
}
void test_arithmetic() {
  mt19937_64 rng(0x5331000);
  constexpr int slots = 64 / lanes;
  for (unsigned int i = 0; i <= maxexp; ++i)
    for (unsigned int j = 0; j <= maxexp; ++j) {
      for (int z = 0; z < slots; z++) {
        assert(isDivisor(i * X(z), j * X(z)) == (i <= j));
        assert(lcmM(i * X(z), j * X(z)) == max(i, j) * X(z));
      }
    }
  U x[64], y[64];
  for (int test = 0; test < 256; ++test) {
    bool good = true;
    M a = 0, b = 0, c = 0;
    for (int j = 0; j < slots; ++j) {
      M left = rng() & maxexp, right = rng() & maxexp;
      a += left * X(j);
      b += right * X(j);
      c += max(left, right) * X(j);
      good = good && left <= right;
    }
    assert(lcmM(a, b) == c && isDivisor(a, b) == good);
    U sum = 0;
    for (int i = 0; i < 64; ++i) {
      x[i] = ((U(rng()) << 64) | rng()) & mask;
      y[i] = ((U(rng()) << 64) | rng()) & mask;
      U r = reference(x[i], y[i]);
      assert(r == mul(x[i], y[i]) && sq(x[i]) == reference(x[i], x[i]));
      sum ^= r;
      if (i % 2)
        assert(GB::dot(x, y, i + 1) == sum);
    }
    assert(!x[0] || reference(x[0], inv(x[0])) == 1);
  }
  for (int s = 1; s <= (lanes == 4 ? 2 : 6); ++s) {
    Param p;
    int length = 2 * s + 1;
    if (length > slots)
      length = s + 1;
    assert(gcd(length, n) == 1);
    p.prepare(length, 2, s);
    for (int j = 0; j < 64; ++j) {
      U a = p.add(x[j]);
      assert(p.output(a) == mul(p.L[0], p.Q(x[j])));
    }
  }
  cout << "Checked field, packing, dot products and skew identities for n=" << n
       << " lanes=" << lanes << "\n";
}
int main(int argc, char **argv) try {
  if (argc == 2 && string(argv[1]) == "--selftest") {
    test_arithmetic();
    return 0;
  }
  if (argc < 5 || argc > 6) {
    cerr << "usage: solver ELL S Z CAP [SHIFT]\n";
    return 2;
  }
  const int ell = stoi(argv[1]), s = stoi(argv[2]), z = stoi(argv[3]);
  GB g;
  g.cap = stoi(argv[4]);
  if (const char *path = getenv("SKEW_LEARN"))
    g.learn = path;
  if (const char *path = getenv("SKEW_REPLAY"))
    g.replay = path;
  g.translates = argc < 6 || stoi(argv[5]) == 1;
  if (ell < 4 || ell > 64 / lanes || s < 1 || s > ell ||
      s > (lanes == 5 ? 6 : 2) || z < 2 || gcd(n, ell) != 1 || gcd(n, s) != 1 ||
      gcd(ell, s) != 1 || (!g.replay.empty() && !g.learn.empty()) ||
      (argc == 6 && string(argv[5]) != "0" && string(argv[5]) != "1") ||
      g.cap < 1 || g.cap > 150000)
    throw invalid_argument("unsupported parameters");
  g.prepare(ell, z, s);
  return g.run() ? 0 : 1;
} catch (const exception &e) {
  cerr << "Trial error: " << e.what() << "\n";
  return 2;
}
