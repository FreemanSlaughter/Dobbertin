// Optional WIP pivot replay. Always check hits against the original power.
#include "field.hpp"
#include <fstream>
#ifndef PACK
#define PACK 5
#endif
static_assert(PACK == 4 || PACK == 5);
#include <cmath>
#include <queue>
#include <unordered_map>
using M = uint64_t;
#if PACK == 4
inline M X(int i) { return 1ULL << (4 * i); }
#else
inline M X(int i) { return 1ULL << (5 * i); }
#endif
inline bool isDivisor(M a, M b) {
#if PACK == 4
  const M h = 0x8888888888888888ull;
#else
  const M h = 0x0842108421084210ull;
#endif
  return !(((((b | h) - (a & ~h)) ^ ~M(0)) & ~(a ^ b) | (a & ~b)) & h);
}
inline M lcmM(M a, M b) {
  M c = a ^ b;
#if PACK == 4
  const M h = 0x8888888888888888ull;
#else
  const M h = 0x0842108421084210ull;
#endif
  M t = (((((b | h) - (a & ~h)) ^ ~M(0)) & ~c) | (a & ~b)) & h;
#if PACK == 4
  t |= t >> 1;
  t |= t >> 2;
#else
  t |= t >> 1;
  t |= t >> 2;
  t |= (t & h) >> 4;
#endif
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
#if PACK == 4
      int j = countr_zero(m) / 4;
      s += W[j] * ((m >> (4 * j)) & 15);
      m &= ~(15ULL << (4 * j));
#else
      int j = countr_zero(m) / 5;
      s += W[j] * ((m >> (5 * j)) & 31);
      m &= ~(31ULL << (5 * j));
#endif
    }
    return s;
  }
  vector<Poly> A;
  vector<vector<U>> cf;
  priority_queue<Pair> pairs;
  vector<int> minimal;
  unordered_map<M, int> reducible;
  long long reductions = 0;
  int divisor(M m) {
    for (int j : minimal)
      if (isDivisor(A[j].lead, m))
        return j;
    return -1;
  }

  struct Node {
    int last = 0, has = 0;
    vector<int> cols;
    int who = -1;
  };
  vector<Node> store;
  vector<M> codes;
  unordered_map<M, int> ids;
  vector<Accum> val;
  int top = -1;
  bool cached = false;
  void setup() {
#if PACK == 4
    const V lim = V(1e14 * min(14.94, 0.67 * l + 2.7 + 2 * (s - 1)));
#else
    const V lim = V(1e14 * min(23.94, 0.67 * l + 3.5 + 3 * (s - 1)));
#endif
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
    if (it == ids.end()) {
      cerr << "Overweight " << weight(m) / 1e14 << "\n";
      abort();
    }
    return it->second;
  }
  inline void include(M m, U h) {
    int id = indexOf(m);
    val[id].lo ^= __m128i(h);
    top = max(top, id);
  }
  void clear() {}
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
          node.who = j;
          for (auto [m, v] : g.terms) {
            int q = indexOf(m + b);
            assert(q < id);
            node.cols.push_back(q);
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
    const auto *__restrict a = cf[node.who].data();
    const auto *__restrict j = node.cols.data();
    int e = cf[node.who].size();
    for (int k = 0; k < e; k++)
      y[j[k]].inc(__m128i(h), __m128i(a[k]));
    return true;
  }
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
    clear();
    if (!f)
      return false;
    int j = A.size();
    A.push_back(move(b));
    cf.emplace_back();
    cf.back().reserve(A.back().terms.size());
    for (auto [m, d] : A.back().terms)
      cf.back().push_back(d);
    if (cached)
      return true;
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
  using APoly = vector<U>;
  U table[16][256];
  void prep() {
    for (int i = 0; i < 16; i++) {
      table[i][0] = 0;
      for (int j = 1; j < 256; j++) {
        int a = j & -j;
        table[i][j] = a == j ? fro((U(j) << (i * 8)) & mask, t0)
                             : table[i][a] ^ table[i][j - a];
      }
    }
  }
  inline U next(U x) const {
    U y = 0;
    for (int i = 0; i < (n + 7) / 8; i++)
      y ^= table[i][(x >> (8 * i)) & 255];
    return y;
  }
  bool witness(U u) {
    U b = output(u);
    if (b)
      return false;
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
    assert(Q(x) == 0);
    cerr << "found\n";
    cout << n << "," << min(t, n - t) << "," << TAIL << ",";
    show(x, cout);
    cout << ",";
    show(x ^ z, cout);
    cout << endl;
    return true;
  }
#ifndef WIDTH
#define WIDTH 4
#endif
  static constexpr int b = WIDTH;
  struct Bmat {
    U a[b][b] = {};
    static Bmat eye() {
      Bmat e;
      for (int i = 0; i < b; i++)
        e.a[i][i] = 1;
      return e;
    }
    bool invb(Bmat &out) const {
      auto c = *this;
      out = eye();
      for (int j = 0; j < b; j++) {
        int k = j;
        while (k < b && !c.a[k][j])
          k++;
        if (k >= b)
          return false;
        if (k != j) {
          swap(c.a[j], c.a[k]);
          swap(out.a[j], out.a[k]);
        }
        U sc = inv(c.a[j][j]);
        for (int i = 0; i < b; i++)
          c.a[j][i] = mul(c.a[j][i], sc), out.a[j][i] = mul(out.a[j][i], sc);
        for (int y = 0; y < b; y++)
          if (y != j) {
            U d = c.a[y][j];
            for (int i = 0; i < b; i++)
              c.a[y][i] ^= mul(c.a[j][i], d),
                  out.a[y][i] ^= mul(out.a[j][i], d);
          }
      }
      return true;
    }
    void plusmul(const Bmat &c, const Bmat &d) {
      for (int i = 0; i < b; i++)
        for (int j = 0; j < b; j++) {
          Accum o;
          for (int k = 0; k < b; k++)
            o.inc(__m128i(c.a[i][k]), __m128i(d.a[k][j]));
          a[i][j] ^= o.pop();
        }
    }
  };
  using Block = vector<Bmat>;
  Block BM(const Block &seq) {
    Bmat eye = Bmat::eye(), old = eye;
    Block C = {eye}, B = C;
    int L = 0, k = 1;
    for (int t = 0; t < (int)seq.size(); t++) {
      Bmat D = seq[t];
      for (int j = 1; j <= L; j++)
        D.plusmul(C[j], seq[t - j]);
      Bmat id, h;
      h.plusmul(D, old);
      Block T = C;
      C.resize(max(C.size(), B.size() + k));
      for (int j = 0; j < (int)B.size(); j++)
        C[k + j].plusmul(h, B[j]);
      if (2 * L <= t) {
        if (!D.invb(id)) {
          cerr << "singular pivot at " << t << "\n";
          return {};
        }
        old = id;
        L = t + 1 - L;
        k = 1;
        B = move(T);
      } else
        k++;
      for (auto &a : C)
        for (auto &row : a.a)
          for (U &x : row)
            x = next(x);
    }
    assert((int)C.size() == L + 1);
    for (auto &a : C)
      for (auto &row : a.a)
        for (U &x : row)
          x = fro(x, (L - (int)seq.size()) * t0);
    reverse(C.begin(), C.end());
    return C;
  }
  bool solve(const Block &p) {
    if (p.empty())
      return false;
    using Row = array<U, b>;
    vector<Row> rows(n * b);
    vector<U> cols(n * b);
    APoly ker;
    for (int j = 0; j < b; j++)
      for (int k = 0; k < n; k++) {
        U z = U(1) << k, x = j == 0 ? z : 0;
        Row w = {};
        for (auto &c : p) {
          for (int i = 0; i < b; i++)
            w[i] ^= mul(z, c.a[i][j]);
          z = next(z);
        }
        bool dep = true;
        for (int i = 0; i < b; i++)
          for (int s = 0; s < n; s++)
            if (w[i] >> s & 1) {
              int j = i * n + s;
              if (!rows[j][i]) {
                rows[j] = w;
                cols[j] = x;
                dep = false;
                goto done;
              }
              x ^= cols[j];
              for (int r = i; r < b; r++)
                w[r] ^= rows[j][r];
            }
      done:
        if (dep && x)
          ker.push_back(x);
      }
    int m = ker.size();
    cerr << "dimension " << m << " time " << sec() << "\n";
    if (m > 25)
      return false;
    APoly lin(m);
    vector<APoly> quad(m, APoly(m));
    U c = output(0);
    for (int i = 0; i < m; i++) {
      lin[i] = output(ker[i]) ^ c;
      for (int j = 0; j < i; j++)
        quad[i][j] = quad[j][i] = output(ker[i] ^ ker[j]) ^ lin[i] ^ lin[j] ^ c;
    }
    int j = 0;
    U w = 0, h = c;
    for (int k = 0; k < (1 << m); k++) {
      if (!h && witness(w))
        return true;
      int i = first(k + 1);
      if (i >= m)
        break;
      h ^= lin[i];
      w ^= ker[i];
      for (int u = j; u; u &= u - 1)
        h ^= quad[i][first(u)];
      j ^= 1 << i;
    }
    return false;
  }
  M shift(M m) {
#if PACK == 4
    return ((m << 4) & (~M(0) >> (4 * (16 - l)))) | ((m >> (4 * (l - 1))) << 1);
#else
    return ((m << 5) & ((1ULL << (5 * l)) - 1)) | ((m >> (5 * (l - 1))) << 1);
#endif
  }
  int staircase(bool finish = false) {
#if PACK == 4
    for (int j = 0; j < l; j++)
      if (divisor(15 * X(j)) < 0)
        return 0;
#else
    for (int j = 0; j < l; j++)
      if (divisor(31 * X(j)) < 0)
        return 0;
#endif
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
    prep();
    cerr << "staircase " << dim << " time " << sec() << "\n";
    vector<vector<pair<int, U>>> L(dim);
    int nz = 0, nonunit = 0;
    for (int i = 0; i < dim; i++) {
      include(shift(base[i]), 1);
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
      nonunit += L[i].size() > 1;
    }
    cerr << "matrix nz " << nz << " nu " << nonunit << " time " << sec()
         << "\n";
    mt19937_64 rng(275);
    auto randu = [&]() -> U { return (U(rng()) << 48 ^ rng()) & mask; };
    int m = (dim + b - 1) / b;
    int d = m * b;
    L.resize(d);
    for (int i = dim; i < d; i++)
      L[i].emplace_back(i, randu());
    struct alignas(32) Track {
      U val[b];
    };
    static_assert(b % 2 == 0);
    vector<Track> src(d), probe(d);
    for (int i = 0; i < d; i++)
      for (int w = 0; w < b; w++)
        src[i].val[w] = w ? randu() : (i == idx[1]), probe[i].val[w] = randu();
    struct Couple {
      __m256i lo = {}, hi = {};
      inline void inc(__m256i x, __m256i y) {
        auto a = _mm256_clmulepi64_epi128(x, y, 0),
             e = _mm256_clmulepi64_epi128(x, y, 0x11),
             r = _mm256_clmulepi64_epi128(x, y, 0x01) ^
                 _mm256_clmulepi64_epi128(x, y, 0x10);
        lo ^= a ^ _mm256_slli_si256(r, 8);
        hi ^= e ^ _mm256_srli_si256(r, 8);
      }
      inline void pop(U *p) {
        p[0] = reduce(U(_mm256_castsi256_si128(lo)),
                      U(_mm256_castsi256_si128(hi)));
        p[1] = reduce(U(_mm256_extracti128_si256(lo, 1)),
                      U(_mm256_extracti128_si256(hi, 1)));
        lo = hi = __m256i{};
      }
    };
    vector<array<Couple, b / 2>> out(d);
    Block seq(2 * m);
    for (auto &term : seq) {
      Accum a[b][b] = {};
      for (int j = 0; j < d; j++) {
        for (int i = 0; i < b; i++)
          for (int h = 0; h < b; h++)
            a[i][h].inc(__m128i(src[j].val[i]), __m128i(probe[j].val[h]));
        __m256i v[b / 2];
        for (int i = 0; i < b; i++)
          src[j].val[i] = next(src[j].val[i]);
        for (int i = 0; i < b / 2; i++)
          v[i] = _mm256_loadu_si256((const __m256i *)(src[j].val + 2 * i));
        for (auto &[k, h] : L[j]) {
          __m256i c = _mm256_broadcastsi128_si256(__m128i(h));
          for (int i = 0; i < b / 2; i++)
            out[k][i].inc(c, v[i]);
        }
      }
      for (int i = 0; i < b; i++)
        for (int j = 0; j < b; j++)
          term.a[i][j] = a[i][j].pop();
      for (int j = 0; j < d; j++)
        for (int i = 0; i < b / 2; i++)
          out[j][i].pop(src[j].val + 2 * i);
    }
    cerr << "sequence " << sec() << "\n";
    auto p = BM(seq);
    cerr << "minimal poly " << p.size() - 1 << " time " << sec() << "\n";
    return solve(p) ? -1 : 0;
  }

  void run() {
    string file = "plan-" + to_string(l) + "-" + to_string(s) + ".txt";
    init();
    ifstream in(file);
    if (in) {
      cached = true;
      int i, j, c = 0;
      M h;
      while (in >> i >> j >> h) {
        assert(i >= 0 && j >= 0 && size_t(i) < A.size() &&
               size_t(j) < A.size());
        M m = lcmM(A[i].lead, A[j].lead);
        append(A[i], m - A[i].lead, 1);
        append(A[j], m - A[j].lead, 1);
        if (!add() || A.back().lead != h) {
          cerr << "plan failed\n";
          abort();
        }
        if (++c % 100 == 0)
          cerr << "replay " << c << " " << sec() << "\n";
      }
      cerr << "replayed " << c << " " << sec() << "\n";
      minimal.clear();
      for (int i = 0; i < A.size(); i++)
        minimal.push_back(i);
      staircase(true);
      return;
    }
    struct Seed {
      int i, j;
      M h;
    };
    vector<Seed> seeds;
    ifstream prior(file + ".new");
    Seed a;
    while (prior >> a.i >> a.j >> a.h)
      seeds.push_back(a);
    if (seeds.size())
      seeds.pop_back();
    cerr << "using " << seeds.size() << " known pivots" << endl;
    size_t pp = 0;
    ofstream log(file + ".resume");

    long long processed = 0;
    while (!pairs.empty()) {
      auto [m, w, i, j] = pairs.top();
      pairs.pop();
      processed++;
      if (processed % 40 == 1) {
        int d = staircase();
        if (d) {
          cerr << "prelim " << d << " ";
          if (l == 11 && s == 3 ? d <= 19500
                                : d < (1800 << max(0, l + 2 * s - 13)))
            break;
        }
      }
      if (processed % 100 == 1)
        cerr << "basis " << A.size() << "/" << minimal.size() << " queue "
             << pairs.size() << " w " << w / 1e14 << " nodes " << store.size()
             << " red " << reductions << " time " << sec() << "\n";
      if (pp < seeds.size() && (seeds[pp].i != i || seeds[pp].j != j))
        continue;
      if (any_of(minimal.begin(), minimal.end(), [&](int q) {
            return q > j && isDivisor(A[q].lead, m) &&
                   lcmM(A[i].lead, A[q].lead) != m &&
                   lcmM(A[j].lead, A[q].lead) != m;
          }))
        continue;
      append(A[i], m - A[i].lead, 1);
      append(A[j], m - A[j].lead, 1);
      if (add()) {
        log << i << " " << j << " " << A.back().lead << "\n";
        if (pp < seeds.size()) {
          assert(A.back().lead == seeds[pp].h);
          if (++pp == seeds.size())
            cerr << "resumed after " << pp << " pivots at " << sec() << endl;
        }
      }
    }
    log.close();
    rename((file + ".resume").c_str(), file.c_str());
    cerr << "final basis " << A.size() << "/" << minimal.size() << " time "
         << sec() << "\n";
    staircase(true);
  }
};
int main(int argc, char **argv) {
  if (argc != 4)
    return 2;
  int length = atoi(argv[1]), z = atoi(argv[2]), s = atoi(argv[3]);
  if (length < 3 || length > 60 / PACK || s < 1 || s > 5 || s >= length ||
      z < 2 || gcd(n, length) != 1 || gcd(n, s) != 1)
    return 2;
  GB g;
  g.prepare(length, z, s);
  g.run();
}
