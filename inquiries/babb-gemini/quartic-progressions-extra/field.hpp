#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstring>
#include <immintrin.h>
#include <iostream>
#include <numeric>
#include <random>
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
inline int deg(int i) { return __builtin_popcount(unsigned(i)); }
inline int first(int i) { return __builtin_ctz(unsigned(i)); }
void show(U x, ostream &out = cerr) {
  if (x > 15)
    show(x >> 4, out);
  out << "0123456789abcdef"[x & 15];
}
chrono::steady_clock::time_point beg = chrono::steady_clock::now();
double sec() {
  return chrono::duration<double>(chrono::steady_clock::now() - beg).count();
}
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
