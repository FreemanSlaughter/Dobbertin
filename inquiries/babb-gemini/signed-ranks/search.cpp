// Optional collision search on binary powers. The Python verifier checks all
// cases independently, including full enumeration for the positive rows.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <numeric>
#include <vector>
using U = std::uint64_t;
using Wide = __uint128_t;

Wide carryless(U x, U y) {
    return (Wide)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0);
}
const U tails[] = {
        0, 0, 3, 3, 3, 5, 3, 3, 27, 3, 9, 5, 9, 27, 33, 3,
        43, 9, 9, 39, 9, 5, 3, 33, 27, 9, 27, 39, 3, 5, 3, 9,
        141, 75, 27, 5, 53, 63, 99, 17, 57, 9, 39, 89, 33, 27, 3, 33};
struct Field {
    int n;
    U M, f;
    explicit Field(int n) : n(n), M((U(1) << n) - 1), f(tails[n]) {}
    U mul(U x, U y) const {
        Wide v = carryless(x, y);
        while (v >> n)
            v = U(v & M) ^ carryless(U(v >> n), f);
        return U(v);
    }
    U power(U x, U d) const {
        U a = 1;
        while (d) {
            if (d & 1)
                a = mul(a, x);
            x = mul(x, x);
            d >>= 1;
        }
        return a;
    }

    void solve(int a, int b) const {
        U d = 0;
        for (int i = 0; i <= b + 64; ++i) {
            auto t = std::int64_t(a) + std::int64_t(i) * std::int64_t(M);
            if (t > 0 && t % b == 0) {
                d = t / b;
                d = 1 + (d - 1) % M;
                break;
            }
        }
        assert(d > 0 && b * d % M == U(std::int64_t(a) + 64 * std::int64_t(M)) % M);
        printf("%d,%d,%d,%lu,", a, b, n, f);
        auto delta = [&](U x) { return power(x, d) ^ power(x ^ 1, d); };
        int bits = std::min(n, 4 + (n + 1) / 2);
        while (true) {
            U size = U(1) << bits;
            std::vector<U> table(size);
            U limit = std::min((M + 1) / 2, size / 2);
            for (U i = 0; i < limit; i++) {
                U x = i * 2, v = delta(x);
                U slot = (v * 0x9e3779b97f4a7c15ULL) >> (64 - bits);
                while (table[slot]) {
                    U y = table[slot] - 1;
                    if (v == delta(y)) {
                        printf("collision,%lu,%lu\n", x, y);
                        return;
                    }
                    slot = (slot + 1) & (size - 1);
                }
                table[slot] = x + 1;
            }
            if (limit == (M + 1) / 2) {
                printf("apn,,\n");
                return;
            }
            ++bits;
            assert(bits <= 27);
        }
    }
};
bool prime(int n) {
    for (int i = 2; i * i <= n; i++)
        if (n % i == 0)
            return false;
    return true;
}
int main() {
    puts("a,b,n,tail,result,x,y");
    for (int b = 1; b <= 29; b += 2)
        for (int a = b + 2; a <= (b == 1 ? 127 : 31); a += 2)
            if (std::gcd(a, b) == 1)
                for (int s : {-1, 1}) {
                    if (b == 1 && (s == 1 || (a & (a + 1)) == 0))
                        continue;
                    U N = s < 0 ? a * b : b * ((a - 1) / 2);
                    for (int n = 2; (U(1) << n) < 100 * N * N * N * N; n++) {
                        if (b > 1 && !prime(n))
                            continue;
                        assert(n < 48);
                        Field F(n);
                        if (std::gcd(U(b), F.M) == 1)
                            F.solve(s * a, b);
                    }
                    fflush(stdout);
                }
}
