// Search for witnesses for four-term progressions in prime dimension 67..79.
// Enumerate the cubic polynomial on an affine binary subspace in normal
// coordinates. Compare values up to cyclic rotation, verifying any match
// with the original field operations. Inspired by the orbit observation in
// the Gemini quartic-progressions search. C++20, x86-64, AVX2 and PCLMUL.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <ctime>
#include <immintrin.h>
#include <iostream>
#include <string>
#include <sys/mman.h>
using namespace std;
using U = uint64_t;
using X = __uint128_t;
int n, t, tail;
X mask;
X mul(X x, X y) {
    X z = 0;
    while (y) {
        if (y & 1)
            z ^= x;
        y >>= 1;
        x <<= 1;
        if (x >> n)
            x ^= (X(1) << n) | tail;
    }
    return z;
}
X sq(X x) { return mul(x, x); }
X f(X x) {
    X p = x;
    for (int i = 1; i <= 3; i++) {
        for (int j = 0; j < t; j++)
            x = sq(x);
        p = mul(p, x);
    }
    return p;
}
X derivative(X x) { return f(x) ^ f(x ^ 1); }
X basis[80];
// A full-rank linear map whose output coordinates rotate under squaring.
// For prime n the conjugates of any nonzero functional span a nonzero
// invariant space. Here we explicitly test for rank n.
void setup() {
    mask = (X(1) << n) - 1;
    for (U seed = 1; seed <= 4096; seed++) {
        X row[80] = {}, x[80] = {};
        U a = seed * 0x9e3779b97f4a7c15ULL;
        for (int i = 0; i < n; i++) {
            X e = X(1) << i;
            for (int j = 0; j < n; j++) {
                x[i] |= X(popcount(U(e) & a) & 1) << j;
                e = sq(e);
            }
            assert(e == X(1) << i);
        }
        int rank = 0;
        for (int i = 0; i < n; i++) {
            X v = x[i];
            basis[i] = v;
            while (v) {
                int k = U(v) ? countr_zero(U(v)) : 64 + countr_zero(U(v >> 64));
                if (!row[k]) {
                    row[k] = v;
                    rank++;
                    break;
                }
                v ^= row[k];
            }
        }
        if (rank == n)
            return;
    }
    cerr << "No cyclic coordinates found for this modulus." << endl;
    exit(2);
}
X normal(X x) {
    X z = 0;
    for (int i = 0; i < n; i++)
        if ((x >> i) & 1)
            z ^= basis[i];
    return z;
}
string hexstr(X x) {
    string s;
    do {
        s.push_back("0123456789abcdef"[x & 15]);
        x >>= 4;
    } while (x);
    reverse(s.begin(), s.end());
    return s;
}
// In F_2[Z]/(Z^n+1), the product U(Z) V(1/Z) is invariant under
// simultaneous cyclic rotation. V records adjacent one bits in U.
// Reversing n bits includes an immaterial extra factor of Z^(n-1).
inline U fingerprint(X x) {
    X b = x & (((x << 1) & mask) | (x >> (n - 1)));
    __m128i rev = _mm_setr_epi8(0, 8, 4, 12, 2, 10, 6, 14, 1, 9, 5, 13, 3, 11, 7, 15);
    __m128i m = _mm_set1_epi8(15), q = (__m128i)b;
    __m128i r = _mm_or_si128(_mm_slli_epi16(_mm_shuffle_epi8(rev, _mm_and_si128(q, m)), 4),
                             _mm_shuffle_epi8(rev, _mm_and_si128(_mm_srli_epi16(q, 4), m)));
    X y = X(_mm_shuffle_epi8(
              r, _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0))) >>
          (128 - n);
    __m128i p = (__m128i)x, v = (__m128i)y;
    X lo = X(_mm_clmulepi64_si128(p, v, 0));
    X mid = X(_mm_xor_si128(_mm_clmulepi64_si128(p, v, 1), _mm_clmulepi64_si128(p, v, 16)));
    U hi = U(_mm_clmulepi64_si128(p, v, 17)[0]);
    U h = U(lo) ^ U(lo >> n) ^ U(mid >> (n - 64)) ^ (hi << (128 - n));
    h ^= h >> 31;
    h *= 0x9e3779b97f4a7c15ULL;
    return h ^ (h >> 32);
}
constexpr int MAX = 38, LOW = 9, R = 1 << LOW;
// Binary algebraic normal form, restricted to x = (index << 1).
// c[0] is the constant term. Entries of b and a use decreasing indices.
struct Cubic {
    X c[MAX + 1], b[MAX][MAX], a[MAX][MAX][MAX];
    static X eval(U i) { return normal(derivative(X(i) << 1)); }
    void init(int k) {
        c[0] = eval(0);
        for (int i = 0; i < k; i++) {
            c[i + 1] = eval(U(1) << i) ^ c[0];
            for (int j = 0; j < i; j++) {
                b[i][j] = eval((U(1) << i) | (U(1) << j)) ^ c[0] ^ c[i + 1] ^ c[j + 1];
                for (int l = 0; l < j; l++)
                    a[i][j][l] = eval((U(1) << i) | (U(1) << j) | (U(1) << l)) ^ c[0] ^ c[i + 1] ^
                                 c[j + 1] ^ c[l + 1] ^ b[i][j] ^ b[i][l] ^ b[j][l];
            }
        }
    }
    // Substitute a toggled bit k with all higher bits fixed.
    void flip(int k) {
        c[0] ^= c[k + 1];
        for (int i = 0; i < k; i++) {
            c[i + 1] ^= b[k][i];
            for (int j = 0; j < i; j++)
                b[i][j] ^= a[k][i][j];
        }
    }
    // Subset sums recover all values on the low nine bits.
    void block(X *v) {
        fill_n(v, R, X(0));
        v[0] = c[0];
        for (int i = 0; i < LOW; i++) {
            v[1 << i] = c[i + 1];
            for (int j = 0; j < i; j++) {
                int p = (1 << i) | (1 << j);
                v[p] = b[i][j];
                for (int l = 0; l < j; l++)
                    v[p | (1 << l)] = a[i][j][l];
            }
        }
        for (int i = 1; i < R; i *= 2)
            for (int j = 0; j < R; j += 2 * i)
                for (int h = 0; h < i; h++)
                    v[j + i + h] ^= v[j + h];
    }
} poly;
bool check(U index, U other) {
    X x = X(index) << 1, y = X(other) << 1;
    X d = derivative(x), e = derivative(y);
    for (int i = 0; i < n; i++) {
        if (d == e && (x ^ y) > 1) {
            assert(derivative(y) == d);
            cout << n << ',' << t << ',' << tail << ',' << hexstr(x) << ',' << hexstr(y) << endl;
            return true;
        }
        y = sq(y);
        e = sq(e);
    }
    return false;
}
// Keep eight fingerprints per cache line. Use consecutive chunks for a
// reproducible enumeration, retaining recent entries if a bin fills.
bool ordered;
U *table;
U buckets, keymask;
clock_t start;
struct Entry {
    U h, index;
};
constexpr unsigned NB = 2048;
constexpr int CAP = 8192;
struct Bucket {
    Entry a[CAP];
    int count;
};
Bucket *bins;
bool flush_bucket(Bucket &group) {
    int size = group.count;
    for (int j = 0; j < size; j++) {
        if (j + 24 < size)
            __builtin_prefetch(table + 8 * (group.a[j + 24].h & buckets), 1, 3);
        auto [h, index] = group.a[j];
        U *p = table + 8 * (h & buckets);
        __m256i a = _mm256_load_si256((__m256i *)p), b = _mm256_load_si256((__m256i *)(p + 4));
        __m256i hm = _mm256_set1_epi64x(h & keymask), m = _mm256_set1_epi64x(keymask);
        auto hits = [&](__m256i x) {
            return _mm256_movemask_pd(
                _mm256_castsi256_pd(_mm256_cmpeq_epi64(_mm256_and_si256(x, m), hm)));
        };
        int match = hits(a) | (hits(b) << 4);
        while (match) {
            U old = p[countr_zero(unsigned(match))];
            if (old && check(index, old & ~keymask))
                return true;
            match &= match - 1;
        }
        __m256i zero = _mm256_setzero_si256();
        auto holes = [&](__m256i x) {
            return _mm256_movemask_pd(_mm256_castsi256_pd(_mm256_cmpeq_epi64(x, zero)));
        };
        int empty = holes(a) | (holes(b) << 4);
        p[empty ? countr_zero(unsigned(empty)) : int(ordered ? h >> 61 : (h >> 32) & 7)] =
            (h & keymask) | index;
    }
    group.count = 0;
    return false;
}
bool run(int k, U offset) {
    if (k > LOW) {
        if (run(k - 1, offset))
            return true;
        poly.flip(k - 1);
        if (run(k - 1, offset + (U(1) << (k - 1))))
            return true;
        poly.flip(k - 1);
        return false;
    }
    alignas(64) X v[R];
    poly.block(v);
    if (!(offset & ((1 << 24) - 1))) {
        assert(v[219] == Cubic::eval(offset + 219));
        X z = v[219];
        assert(fingerprint(z) == fingerprint(((z << 1) & mask) | (z >> (n - 1))));
        if (!(offset & ((1 << 27) - 1)))
            cerr << n << " " << t << " " << offset << " "
                 << double(clock() - start) / CLOCKS_PER_SEC << "s" << endl;
    }
    for (int i = 0; i < R; i++) {
        U h = fingerprint(v[i]);
        auto bin = ordered ? 0 : (h & buckets) >> (bit_width(buckets) - countr_zero(NB));
        Bucket &group = bins[bin];
        group.a[group.count++] = {h, offset + i};
        if (group.count == (ordered ? R : CAP) && flush_bucket(group))
            return true;
    }
    return false;
}
int main(int argc, char **argv) {
    ordered = argc == 7 && string(argv[6]) == "--ordered";
    if (argc != 6 && !ordered) {
        cerr << "usage: search n t tail table_bits limit_bits [--ordered]" << endl;
        return 2;
    }
    n = atoi(argv[1]);
    t = atoi(argv[2]);
    tail = atoi(argv[3]);
    int bits = atoi(argv[4]), limit = atoi(argv[5]);
    if (!(n == 67 || n == 71 || n == 73 || n == 79) || t <= 0 || t >= n || bits < 14 || bits > 32 ||
        limit > MAX || limit < LOW || tail <= 0)
        return 2;
    if (!(tail & 1) || (popcount(unsigned(tail)) & 1))
        return 2;
    X z = 2;
    for (int i = 0; i < n; ++i)
        z = sq(z);
    if (z != 2)
        return 2;
    start = clock();
    setup();
    buckets = (U(1) << (bits - 3)) - 1;
    keymask = ~((U(1) << limit) - 1);
    bins = (Bucket *)mmap(nullptr, sizeof(Bucket) * NB, PROT_READ | PROT_WRITE,
                          MAP_PRIVATE | MAP_ANONYMOUS, -1, 0);
    table = (U *)mmap(nullptr, U(8) << bits, PROT_READ | PROT_WRITE, MAP_PRIVATE | MAP_ANONYMOUS,
                      -1, 0);
    if (table == MAP_FAILED || bins == MAP_FAILED)
        return 2;
    madvise(table, U(8) << bits, MADV_HUGEPAGE);
    madvise(bins, sizeof(Bucket) * NB, MADV_HUGEPAGE);
    poly.init(limit);
    if (!run(limit, 0)) {
        for (unsigned i = 0; i < NB; i++)
            if (flush_bucket(bins[i]))
                return 0;
        return 1;
    }
    cerr << "complete " << double(clock() - start) / CLOCKS_PER_SEC << "s" << endl;
}
