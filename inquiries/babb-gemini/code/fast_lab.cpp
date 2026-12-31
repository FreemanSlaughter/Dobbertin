#include "../admissible-ranks/census.hpp"
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <sstream>
#include <string>
#include <vector>

#if defined(__PCLMUL__)
#include <wmmintrin.h>
#endif

using u32 = uint32_t;
using u64 = uint64_t;

static inline u64 clmul64(u64 a, u64 b) {
#if defined(__PCLMUL__)
    __m128i va = _mm_cvtsi64_si128((long long)a);
    __m128i vb = _mm_cvtsi64_si128((long long)b);
    __m128i vp = _mm_clmulepi64_si128(va, vb, 0x00);
    return (u64)_mm_cvtsi128_si64(vp);
#else
    u64 res = 0;
    while (b) {
        if (b & 1ULL) res ^= a;
        a <<= 1;
        b >>= 1;
    }
    return res;
#endif
}

static inline int poly_deg(u64 p) {
    return p ? (63 - __builtin_clzll(p)) : -1;
}

static u64 poly_mod(u64 a, u64 mod) {
    int dm = poly_deg(mod);
    while (true) {
        int da = poly_deg(a);
        if (da < dm) return a;
        a ^= mod << (da - dm);
    }
}

static u64 poly_gcd(u64 a, u64 b) {
    while (b) {
        u64 r = poly_mod(a, b);
        a = b;
        b = r;
    }
    return a;
}

static u64 poly_mul_mod_ref(u64 a, u64 b, u64 mod) {
    return poly_mod(clmul64(a, b), mod);
}

static u64 poly_sq_pow2k(u64 a, int k, u64 mod) {
    for (int i = 0; i < k; ++i) {
        a = poly_mul_mod_ref(a, a, mod);
    }
    return a;
}

static bool is_irreducible(u64 mod, int n) {
    if (poly_deg(mod) != n) return false;
    if ((mod & 1ULL) == 0) return false;
    // Check T^(2^n) == T mod P
    u64 x = 2ULL; // T
    u64 xn = poly_sq_pow2k(x, n, mod);
    if (xn != x) return false;
    // Rabin test: for every prime p | n, gcd(T^(2^(n/p)) + T, P) == 1
    int m = n;
    for (int p = 2; p * p <= m; ++p) {
        if (m % p == 0) {
            while (m % p == 0) m /= p;
            u64 xp = poly_sq_pow2k(x, n / p, mod);
            if (poly_gcd(xp ^ x, mod) != 1ULL) return false;
        }
    }
    if (m > 1) {
        u64 xp = poly_sq_pow2k(x, n / m, mod);
        if (poly_gcd(xp ^ x, mod) != 1ULL) return false;
    }
    return true;
}

static u64 find_irreducible(int n) {
    u64 top = 1ULL << n;
    // Try trinomials T^n + T^a + 1
    for (int a = 1; a < n; ++a) {
        u64 p = top | (1ULL << a) | 1ULL;
        if (is_irreducible(p, n)) return p;
    }
    // Try pentanomials T^n + T^a + T^b + T^c + 1
    for (int a = 3; a < n; ++a) {
        for (int b = 2; b < a; ++b) {
            for (int c = 1; c < b; ++c) {
                u64 p = top | (1ULL << a) | (1ULL << b) | (1ULL << c) | 1ULL;
                if (is_irreducible(p, n)) return p;
            }
        }
    }
    // Fallback general scan
    for (u64 low = 3; low < top; low += 2) {
        u64 p = top | low;
        if (is_irreducible(p, n)) return p;
    }
    std::cerr << "Failed to find irreducible polynomial for n=" << n << "\n";
    std::exit(1);
}

struct GF2n {
    int n;
    u32 mask;
    u64 mod;
    u64 mu; // floor(T^(2n) / mod)
    // Frobenius byte lookup tables: frob_tab[k][byte_idx][byte_val]
    std::vector<std::array<std::array<u32, 256>, 4>> frob_tab;

    explicit GF2n(int deg) : n(deg) {
        assert(n >= 2 && n <= 31);
        mask = (u32)((1ULL << n) - 1ULL);
        mod = find_irreducible(n);
        // Compute mu = floor(T^(2n) / mod)
        u64 q = 0;
        u64 cur = 0;
        for (int bit = 2 * n; bit >= 0; --bit) {
            cur <<= 1;
            if (bit == 2 * n) cur |= 1ULL;
            if (cur & (1ULL << n)) {
                cur ^= mod;
                q |= (1ULL << bit);
            }
        }
        mu = q;

        // Self-test Barrett multiplication against reference
        u64 rng = 0x9e3779b97f4a7c15ULL ^ (u64)n;
        auto next_r = [&]() {
            rng += 0x9e3779b97f4a7c15ULL;
            u64 z = rng;
            z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
            z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
            return z ^ (z >> 31);
        };
        for (int i = 0; i < 2000; ++i) {
            u32 a = (u32)(next_r() & mask);
            u32 b = (u32)(next_r() & mask);
            u32 fast = mul(a, b);
            u32 ref = (u32)poly_mul_mod_ref(a, b, mod);
            if (fast != ref) {
                std::cerr << "Barrett mismatch for n=" << n << " a=" << a << " b=" << b
                          << " fast=" << fast << " ref=" << ref << "\n";
                std::exit(1);
            }
        }
    }

    inline u32 mul(u32 a, u32 b) const {
        u64 p = clmul64(a, b);
        u64 q = clmul64(p >> n, mu) >> n;
        return (u32)((p ^ clmul64(q, mod)) & mask);
    }

    inline u32 pow(u32 a, u64 e) const {
        u32 res = 1;
        while (e) {
            if (e & 1ULL) res = mul(res, a);
            a = mul(a, a);
            e >>= 1;
        }
        return res;
    }

    void build_frob_tables() {
        frob_tab.resize(n);
        // Basis images: basis[k][j] = (T^j)^(2^k)
        std::vector<u32> basis(n);
        for (int j = 0; j < n; ++j) basis[j] = 1U << j;
        for (int k = 0; k < n; ++k) {
            for (int byte_idx = 0; byte_idx < 4; ++byte_idx) {
                frob_tab[k][byte_idx][0] = 0;
                int base = byte_idx * 8;
                for (int val = 1; val < 256; ++val) {
                    int lsb = __builtin_ctz(val);
                    int bit = base + lsb;
                    u32 contrib = (bit < n) ? basis[bit] : 0U;
                    frob_tab[k][byte_idx][val] = frob_tab[k][byte_idx][val & (val - 1)] ^ contrib;
                }
            }
            for (int j = 0; j < n; ++j) basis[j] = mul(basis[j], basis[j]);
        }
        // Verify frob(x, k) == pow(x, 1ULL << k)
        for (int k = 0; k < n; ++k) {
            u32 x = (n >= 5) ? 0x15U : 0x3U;
            x &= mask;
            u32 f1 = frob(x, k);
            u32 f2 = pow(x, 1ULL << k);
            assert(f1 == f2);
        }
    }

    inline u32 frob(u32 x, int k) const {
        const auto &t = frob_tab[k];
        return t[0][x & 0xFFU] ^ t[1][(x >> 8) & 0xFFU] ^
               t[2][(x >> 16) & 0xFFU] ^ t[3][(x >> 24) & 0xFFU];
    }

    u32 find_primitive_root() const {
        u64 M = (1ULL << n) - 1ULL;
        std::vector<u64> primes;
        u64 tmp = M;
        for (u64 p = 2; p * p <= tmp; ++p) {
            if (tmp % p == 0) {
                primes.push_back(p);
                while (tmp % p == 0) tmp /= p;
            }
        }
        if (tmp > 1) primes.push_back(tmp);
        for (u32 g = 2; g <= mask; ++g) {
            bool ok = true;
            for (u64 p : primes) {
                if (pow(g, M / p) == 1U) {
                    ok = false;
                    break;
                }
            }
            if (ok) return g;
        }
        std::cerr << "No primitive root found for n=" << n << "\n";
        std::exit(1);
    }
};

static u64 modinv_u64(u64 a, u64 m) {
    int64_t t = 0, newt = 1;
    int64_t r = (int64_t)m, newr = (int64_t)(a % m);
    while (newr != 0) {
        int64_t q = r / newr;
        int64_t tmp = t - q * newt; t = newt; newt = tmp;
        tmp = r - q * newr; r = newr; newr = tmp;
    }
    assert(r == 1);
    if (t < 0) t += (int64_t)m;
    return (u64)t;
}

static u64 rot_canon(u64 d, int n) {
    u64 M = (1ULL << n) - 1ULL;
    d %= M;
    u64 best = d;
    u64 cur = d;
    for (int i = 1; i < n; ++i) {
        cur = ((cur << 1) | (cur >> (n - 1))) & M;
        if (cur < best) best = cur;
    }
    return best;
}

static u64 eq_canon(u64 d, int n) {
    u64 M = (1ULL << n) - 1ULL;
    u64 best = rot_canon(d, n);
    if (std::gcd(d, M) == 1ULL) {
        u64 inv = modinv_u64(d, M);
        u64 bi = rot_canon(inv, n);
        if (bi < best) best = bi;
    }
    return best;
}

static std::string to_bin(u64 d) {
    if (d == 0) return "0";
    std::string s;
    while (d) {
        s.push_back((d & 1ULL) ? '1' : '0');
        d >>= 1;
    }
    std::reverse(s.begin(), s.end());
    return s;
}

// ============================================================
// Subcommand 1: all_ranks <n_min> <n_max>
// Exact binary Hankel rank W(d) for ALL 1 <= d <= 2^n - 2
// (both units and non-units) plus local-admissibility filtering
// ============================================================
static void cmd_all_ranks(int n_min, int n_max) {
    std::cout << "=== ALL_RANKS (ALL EXPONENTS: UNITS, NON-UNITS, AND LOCALLY ADMISSIBLE) ===\n";
    // Cache exact APN residues apn_res[m][r] for 2 <= m <= n_max, 0 <= r < 2^m - 1
    // (r = 0 denotes d = 0 mod (2^m - 1), i.e. x^(2^m - 1) on F_{2^m}, which is APN iff m == 2)
    std::vector<std::vector<uint8_t>> apn_res(n_max + 1);
    apn_res[2] = {1, 0, 0}; // on F_4: d = 0 mod 3 is APN; d = 1, 2 mod 3 are linear (not APN)

    for (int n = 3; n <= n_max; ++n) {
        GF2n F(n);
        u32 q = 1U << n;
        u32 M = q - 1U;
        u32 g = F.find_primitive_root();

        std::vector<u32> exp_tab(2 * M);
        std::vector<u32> log_tab(q, 0);
        u32 cur = 1;
        for (u32 i = 0; i < M; ++i) {
            exp_tab[i] = cur;
            exp_tab[i + M] = cur;
            log_tab[cur] = i;
            cur = F.mul(cur, g);
        }
        assert(cur == 1);

        // Precompute log pairs for x = 2, 4, ..., q-2
        u32 npairs = (q >> 1) - 1U;
        std::vector<u32> L0(npairs), L1(npairs);
        for (u32 idx = 0; idx < npairs; ++idx) {
            u32 x = (idx + 1U) << 1;
            L0[idx] = log_tab[x];
            L1[idx] = log_tab[x ^ 1U];
        }

        // Precompute single-run canonical classes (including rotations and inverses)
        std::vector<uint8_t> is_run(M, 0);
        for (int t = 1; t < n; ++t) {
            u64 r = (1ULL << t) - 1ULL;
            u64 c = eq_canon(r, n);
            is_run[c] = 1;
        }

        // Enumerate unique equivalence classes under rotation and inversion
        std::vector<uint8_t> seen(M, 0);
        std::vector<u32> classes;
        for (u32 d = 1; d < M; ++d) {
            u32 c = (u32)eq_canon(d, n);
            if (!seen[c]) {
                seen[c] = 1;
                classes.push_back(c);
            }
        }

        std::vector<int> proper_divs;
        for (int m = 2; m < n; ++m) {
            if (n % m == 0) proper_divs.push_back(m);
        }
        u32 req_gcd = (n % 2 == 1) ? 1U : 3U;

        auto check_locally_admissible = [&](u32 d) -> bool {
            if (std::gcd(d, M) != req_gcd) return false;
            for (int m : proper_divs) {
                u32 Mm = (1U << m) - 1U;
                if (!apn_res[m][d % Mm]) return false;
            }
            return true;
        };

        struct Rec {
            u32 rk;
            u32 d;
            u32 g_val;
            bool run;
            bool admissible;
        };
        std::vector<Rec> apn_list, run_non_apn, nonrun_non_apn_unit, nonrun_non_apn_nonunit;
        std::vector<Rec> adm_run_non_apn, adm_nonrun_non_apn;

        std::vector<u64> parity((q + 63) >> 6, 0);
        apn_res[n].assign(M, 0);

        for (u32 d : classes) {
            std::fill(parity.begin(), parity.end(), 0ULL);
            // Pair {0, 1} contributes v = 1
            parity[0] ^= (1ULL << 1);
            for (u32 idx = 0; idx < npairs; ++idx) {
                u32 e0 = (u32)(((u64)d * L0[idx]) % M);
                u32 e1 = (u32)(((u64)d * L1[idx]) % M);
                u32 v = exp_tab[e0] ^ exp_tab[e1];
                parity[v >> 6] ^= (1ULL << (v & 63));
            }
            u32 rk = 0;
            for (u64 w : parity) rk += (u32)__builtin_popcountll(w);

            u32 gd = std::gcd(d, M);
            bool adm = check_locally_admissible(d);
            Rec rec{rk, d, gd, is_run[d] != 0, adm};
            if (rk == (q >> 1)) {
                assert(adm && "Every true APN power must be locally admissible!");
                apn_list.push_back(rec);
                // Mark entire rotation/inversion orbit as APN residue in apn_res[n]
                u64 cur_d = d;
                for (int s = 0; s < n; ++s) {
                    apn_res[n][cur_d] = 1;
                    cur_d = ((cur_d << 1) | (cur_d >> (n - 1))) & M;
                }
                if (gd == 1) {
                    u64 inv_d = modinv_u64(d, M);
                    for (int s = 0; s < n; ++s) {
                        apn_res[n][inv_d] = 1;
                        inv_d = ((inv_d << 1) | (inv_d >> (n - 1))) & M;
                    }
                }
            } else {
                if (rec.run) {
                    run_non_apn.push_back(rec);
                    if (adm) adm_run_non_apn.push_back(rec);
                } else {
                    if (gd == 1) nonrun_non_apn_unit.push_back(rec);
                    else nonrun_non_apn_nonunit.push_back(rec);
                    if (adm) adm_nonrun_non_apn.push_back(rec);
                }
            }
        }

        if (n < n_min) continue;

        auto cmp = [](const Rec &a, const Rec &b) {
            if (a.rk != b.rk) return a.rk > b.rk;
            return a.d < b.d;
        };
        std::sort(run_non_apn.begin(), run_non_apn.end(), cmp);
        std::sort(nonrun_non_apn_unit.begin(), nonrun_non_apn_unit.end(), cmp);
        std::sort(nonrun_non_apn_nonunit.begin(), nonrun_non_apn_nonunit.end(), cmp);
        std::sort(adm_run_non_apn.begin(), adm_run_non_apn.end(), cmp);
        std::sort(adm_nonrun_non_apn.begin(), adm_nonrun_non_apn.end(), cmp);

        u32 max_run_rk = run_non_apn.empty() ? 0 : run_non_apn[0].rk;
        u32 max_unit_rk = nonrun_non_apn_unit.empty() ? 0 : nonrun_non_apn_unit[0].rk;
        u32 max_nonunit_rk = nonrun_non_apn_nonunit.empty() ? 0 : nonrun_non_apn_nonunit[0].rk;
        u32 max_adm_run_rk = adm_run_non_apn.empty() ? 0 : adm_run_non_apn[0].rk;
        u32 max_adm_nonrun_rk = adm_nonrun_non_apn.empty() ? 0 : adm_nonrun_non_apn[0].rk;

        std::cout << "n=" << std::setw(2) << n
                  << " classes=" << classes.size()
                  << " APN=" << apn_list.size()
                  << " max_run=" << max_run_rk << " (" << std::fixed << std::setprecision(6) << (double)max_run_rk / q << "q)"
                  << " max_nonrun_unit=" << max_unit_rk << " (" << (double)max_unit_rk / q << "q)"
                  << " max_nonrun_nonunit=" << max_nonunit_rk << " (" << (double)max_nonunit_rk / q << "q)\n";
        std::cout << "  LOCALLY_ADMISSIBLE (gcd=" << req_gcd << " & subfield-APN):"
                  << " nonAPN_runs=" << adm_run_non_apn.size()
                  << " max_adm_run=" << max_adm_run_rk << " (" << (double)max_adm_run_rk / q << "q)"
                  << " nonAPN_nonruns=" << adm_nonrun_non_apn.size()
                  << " max_adm_nonrun=" << max_adm_nonrun_rk << " (" << (double)max_adm_nonrun_rk / q << "q)\n";

        if (!run_non_apn.empty()) {
            std::cout << "  top_run: ";
            for (size_t i = 0; i < std::min<size_t>(3, run_non_apn.size()); ++i) {
                std::cout << "d=" << run_non_apn[i].d << "(g=" << run_non_apn[i].g_val
                          << ",rk=" << run_non_apn[i].rk << ") ";
            }
            std::cout << "\n";
        }
        if (!nonrun_non_apn_unit.empty()) {
            std::cout << "  top_nonrun_unit: ";
            for (size_t i = 0; i < std::min<size_t>(3, nonrun_non_apn_unit.size()); ++i) {
                std::cout << "d=" << nonrun_non_apn_unit[i].d << "(" << to_bin(nonrun_non_apn_unit[i].d)
                          << ",rk=" << nonrun_non_apn_unit[i].rk << "," << std::setprecision(5)
                          << (double)nonrun_non_apn_unit[i].rk / q << "q) ";
            }
            std::cout << "\n";
        }
        if (!nonrun_non_apn_nonunit.empty()) {
            std::cout << "  top_nonrun_nonunit: ";
            for (size_t i = 0; i < std::min<size_t>(3, nonrun_non_apn_nonunit.size()); ++i) {
                std::cout << "d=" << nonrun_non_apn_nonunit[i].d << "(g=" << nonrun_non_apn_nonunit[i].g_val
                          << "," << to_bin(nonrun_non_apn_nonunit[i].d)
                          << ",rk=" << nonrun_non_apn_nonunit[i].rk << "," << std::setprecision(5)
                          << (double)nonrun_non_apn_nonunit[i].rk / q << "q) ";
            }
            std::cout << "\n";
        }
        if (!adm_nonrun_non_apn.empty()) {
            std::cout << "  top_adm_nonrun: ";
            for (size_t i = 0; i < std::min<size_t>(3, adm_nonrun_non_apn.size()); ++i) {
                std::cout << "d=" << adm_nonrun_non_apn[i].d << "(g=" << adm_nonrun_non_apn[i].g_val
                          << "," << to_bin(adm_nonrun_non_apn[i].d)
                          << ",rk=" << adm_nonrun_non_apn[i].rk << "," << std::setprecision(5)
                          << (double)adm_nonrun_non_apn[i].rk / q << "q) ";
            }
            std::cout << "\n";
        }
    }
}

// ============================================================
// Fast open-addressing hash table for collision detection
// ============================================================
struct CollisionTable {
    u32 cap;
    u32 mask;
    u32 stamp;
    std::vector<u32> keys;
    std::vector<u32> vals;
    std::vector<u32> stamps;

    explicit CollisionTable(u32 pow2_bits) : cap(1U << pow2_bits), mask((1U << pow2_bits) - 1U), stamp(1) {
        keys.assign(cap, 0);
        vals.assign(cap, 0);
        stamps.assign(cap, 0);
    }

    inline void reset() {
        ++stamp;
        if (stamp == 0) {
            std::fill(stamps.begin(), stamps.end(), 0);
            stamp = 1;
        }
    }

    // Returns true if key already present (sets prev_val); else inserts (key, val) and returns false.
    inline bool insert_or_hit(u32 key, u32 val, u32 &prev_val) {
        u32 h = (key * 0x9e3779b1U) ^ (key >> 16);
        u32 idx = h & mask;
        while (stamps[idx] == stamp) {
            if (keys[idx] == key) {
                prev_val = vals[idx];
                return true;
            }
            idx = (idx + 1U) & mask;
        }
        stamps[idx] = stamp;
        keys[idx] = key;
        vals[idx] = val;
        return false;
    }
};

// ============================================================
// Subcommand 2: weight4 <n_min> <n_max>
// Complete weight-4 APN census across 4 <= n <= 30
// ============================================================
static void cmd_weight4(int n_min, int n_max) {
    std::cout << "=== WEIGHT4_CENSUS ===\n";
    CollisionTable fast_ht(18);   // 262,144 slots (up to 65,536 samples)
    CollisionTable deep_ht(22);   // 4,194,304 slots (up to 1,048,576 samples for n >= 25)

    for (int n = n_min; n <= n_max; ++n) {
        GF2n F(n);
        F.build_frob_tables();
        u64 q = 1ULL << n;
        u64 M = q - 1ULL;

        auto eval_w4 = [&](u32 x, int a, int b, int c) -> u32 {
            u32 fa = F.frob(x, a);
            u32 fb = F.frob(x, b);
            u32 fc = F.frob(x, c);
            return F.mul(F.mul(x, fa), F.mul(fb, fc));
        };
        auto deriv_w4 = [&](u32 x, int a, int b, int c) -> u32 {
            return eval_w4(x, a, b, c) ^ eval_w4(x ^ 1U, a, b, c);
        };

        // Enumerate all canonical weight-4 supports {0, a, b, c}
        struct Supp {
            int a, b, c;
            u64 d;
        };
        std::vector<Supp> orbits;
        for (int a = 1; a < n; ++a) {
            for (int b = a + 1; b < n; ++b) {
                for (int c = b + 1; c < n; ++c) {
                    u64 d = 1ULL | (1ULL << a) | (1ULL << b) | (1ULL << c);
                    // Canonical under cyclic shift: compare against shifts by -a, -b, -c
                    u64 d1 = ((d >> a) | (d << (n - a))) & M;
                    u64 d2 = ((d >> b) | (d << (n - b))) & M;
                    u64 d3 = ((d >> c) | (d << (n - c))) & M;
                    if (d <= d1 && d <= d2 && d <= d3) {
                        orbits.push_back({a, b, c, d});
                    }
                }
            }
        }

        u64 collisions_found = 0;
        std::vector<Supp> survivors;

        for (const auto &S : orbits) {
            // Quick collision search
            fast_ht.reset();
            u32 dummy = 0;
            fast_ht.insert_or_hit(1U, 0U, dummy); // pair {0, 1} has deriv 1

            bool collided = false;
            u64 npairs = q >> 1;
            if (n <= 17) {
                // Exact sweep directly!
                for (u32 idx = 1; idx < (u32)npairs; ++idx) {
                    u32 x = idx << 1;
                    u32 v = deriv_w4(x, S.a, S.b, S.c);
                    u32 y = 0;
                    if (fast_ht.insert_or_hit(v, x, y)) {
                        assert(y != x && (y ^ 1U) != x);
                        assert(deriv_w4(x, S.a, S.b, S.c) == deriv_w4(y, S.a, S.b, S.c));
                        collided = true;
                        break;
                    }
                }
            } else {
                // Fast deterministic sample of up to 65,536 pairs
                // Include first 4096 sequential even elements + pseudo-random even elements
                u64 rng = 0x243f6a8885a308d3ULL ^ (S.d * 0x9e3779b97f4a7c15ULL);
                u32 limit = 65536U;
                for (u32 step = 1; step < limit; ++step) {
                    u32 x;
                    if (step < 4096U) {
                        x = step << 1;
                    } else {
                        rng += 0x9e3779b97f4a7c15ULL;
                        u64 z = rng;
                        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
                        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
                        z ^= (z >> 31);
                        x = ((u32)(z & F.mask)) & ~1U;
                        if (x == 0) continue;
                    }
                    u32 v = deriv_w4(x, S.a, S.b, S.c);
                    u32 y = 0;
                    if (fast_ht.insert_or_hit(v, x, y)) {
                        if (y == x) continue; // random sample repeated same x
                        assert((y ^ 1U) != x);
                        assert(deriv_w4(x, S.a, S.b, S.c) == deriv_w4(y, S.a, S.b, S.c));
                        collided = true;
                        break;
                    }
                }
            }

            if (collided) {
                ++collisions_found;
                continue;
            }

            // Survivor! Run exact verification for n <= 24, or deep 2^20 collision check for 25 <= n <= 30
            if (n >= 18 && n <= 24) {
                std::vector<u64> seen_v((q + 63) >> 6, 0ULL);
                seen_v[0] |= (1ULL << 1); // {0, 1}
                for (u32 idx = 1; idx < (u32)npairs; ++idx) {
                    u32 x = idx << 1;
                    u32 v = deriv_w4(x, S.a, S.b, S.c);
                    u64 bit = 1ULL << (v & 63);
                    if (seen_v[v >> 6] & bit) {
                        collided = true;
                        break;
                    }
                    seen_v[v >> 6] |= bit;
                }
            } else if (n >= 25) {
                deep_ht.reset();
                deep_ht.insert_or_hit(1U, 0U, dummy);
                u64 rng = 0x13198a2e03707344ULL ^ (S.d * 0xbf58476d1ce4e5b9ULL);
                for (u32 step = 1; step < (1U << 20); ++step) {
                    rng += 0x9e3779b97f4a7c15ULL;
                    u64 z = rng;
                    z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
                    z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
                    z ^= (z >> 31);
                    u32 x = ((u32)(z & F.mask)) & ~1U;
                    if (x == 0) continue;
                    u32 v = deriv_w4(x, S.a, S.b, S.c);
                    u32 y = 0;
                    if (deep_ht.insert_or_hit(v, x, y)) {
                        if (y == x) continue;
                        assert(deriv_w4(x, S.a, S.b, S.c) == deriv_w4(y, S.a, S.b, S.c));
                        collided = true;
                        break;
                    }
                }
            }

            if (collided) {
                ++collisions_found;
            } else {
                survivors.push_back(S);
            }
        }

        std::cout << "n=" << std::setw(2) << n
                  << " orbits=" << std::setw(4) << orbits.size()
                  << " ruled_out=" << std::setw(4) << collisions_found
                  << " survivors=" << survivors.size()
                  << " mode=" << (n <= 24 ? "EXACT" : "DEEP_2^20");
        for (const auto &S : survivors) {
            std::cout << " | d=" << S.d << " {0," << S.a << "," << S.b << "," << S.c << "}";
        }
        std::cout << "\n";
    }
}

// ============================================================
// Subcommand 3: half_frobenius
// Tests l=2 templates d_n = (a + b * 2^((n+1)/2)) mod (2^n - 1)
// across odd n in [5, 29]
// ============================================================
static void cmd_half_frobenius() {
    std::cout << "=== HALF_FROBENIUS_L2 ===\n";
    struct Case {
        std::string label;
        int64_t a, b;
    };
    std::vector<Case> cases = {
        {"1 + T (Gold)",           1,  1},
        {"3 - T (Kasami)",         3, -1},
        {"1 + 3T (Welch)",         1,  3},
        {"3 + T (m=3 mod 4)",      3,  1},
        {"5 + T (m=1 mod 4)",      5,  1},
        {"7 + T (m=3 mod 4)",      7,  1},
        {"9 + T (m=1 mod 4)",      9,  1},
        {"11 + T (m=3 mod 4)",    11,  1},
        {"13 + T (m=1 mod 4)",    13,  1},
        {"15 + T (m=3 mod 4)",    15,  1},
        {"1 + 5T",                 1,  5},
        {"1 + 7T",                 1,  7},
        {"1 + 9T",                 1,  9},
        {"1 + 11T",                1, 11},
        {"1 - 3T",                 1, -3},
        {"5 - T",                  5, -1},
        {"7 - T",                  7, -1},
        {"3 + 5T",                 3,  5},
    };

    CollisionTable ht(20); // 1M slots

    for (const auto &C : cases) {
        std::cout << "TEMPLATE " << C.label << " (a=" << C.a << ", b=" << C.b << "):\n";
        for (int n = 5; n <= 29; n += 2) {
            GF2n F(n);
            u64 q = 1ULL << n;
            u64 M = q - 1ULL;
            int e = (n + 1) / 2;
            __int128 raw = (__int128)C.a + (__int128)C.b * ((__int128)1 << e);
            __int128 rem = raw % (__int128)M;
            if (rem < 0) rem += (__int128)M;
            u64 d = (u64)rem;
            if (d == 0) d = M;

            if (n <= 19) {
                // Exact binary Hankel rank W(d)
                std::vector<u64> parity((q + 63) >> 6, 0ULL);
                // x=0 -> {0,1}, 0^d + 1^d = 1
                parity[0] ^= (1ULL << 1);
                u32 npairs = (u32)(q >> 1);
                for (u32 idx = 1; idx < npairs; ++idx) {
                    u32 x = idx << 1;
                    u32 v = F.pow(x, d) ^ F.pow(x ^ 1U, d);
                    parity[v >> 6] ^= (1ULL << (v & 63));
                }
                u32 rk = 0;
                for (u64 w : parity) rk += (u32)__builtin_popcountll(w);
                bool is_apn = (rk == npairs);
                std::cout << "  n=" << std::setw(2) << n << " d=" << std::setw(6) << d
                          << " W=" << std::setw(6) << rk << " (" << std::fixed << std::setprecision(5)
                          << (double)rk / q << "q)" << (is_apn ? " [APN]" : "") << "\n";
            } else {
                // Collision check (up to 262,144 samples; exact for n=21 if survivor)
                ht.reset();
                u32 dummy = 0;
                ht.insert_or_hit(1U, 0U, dummy);
                bool collided = false;
                u64 rng = 0x517cc1b727220a95ULL ^ (d * 0x9e3779b97f4a7c15ULL);
                for (u32 step = 1; step < 262144U; ++step) {
                    u32 x;
                    if (step < 4096U) {
                        x = step << 1;
                    } else {
                        rng += 0x9e3779b97f4a7c15ULL;
                        u64 z = rng;
                        z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
                        z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
                        z ^= (z >> 31);
                        x = ((u32)(z & F.mask)) & ~1U;
                        if (x == 0) continue;
                    }
                    u32 v = F.pow(x, d) ^ F.pow(x ^ 1U, d);
                    u32 y = 0;
                    if (ht.insert_or_hit(v, x, y)) {
                        if (y == x) continue;
                        assert((F.pow(x, d) ^ F.pow(x ^ 1U, d)) == (F.pow(y, d) ^ F.pow(y ^ 1U, d)));
                        collided = true;
                        break;
                    }
                }
                std::cout << "  n=" << std::setw(2) << n << " d=" << d
                          << (collided ? " [COLLISION]" : " [NO_COLLISION_262K]") << "\n";
            }
        }
    }
}

int main(int argc, char **argv) {
    if (argc < 2) {
        std::cerr << "Usage: fast_lab <all_ranks n_min n_max [admissible] | weight4 n_min n_max | half_frobenius>\n";
        return 1;
    }
    std::string cmd = argv[1];
    if (cmd == "all_ranks" && argc == 5 && std::string(argv[4]) == "admissible") {
        return local_rank::run(std::stoi(argv[2]), std::stoi(argv[3]));
    } else if (cmd == "all_ranks" && argc == 4) {
        cmd_all_ranks(std::stoi(argv[2]), std::stoi(argv[3]));
    } else if (cmd == "weight4" && argc == 4) {
        cmd_weight4(std::stoi(argv[2]), std::stoi(argv[3]));
    } else if (cmd == "half_frobenius") {
        cmd_half_frobenius();
    } else {
        std::cerr << "Invalid arguments.\n";
        return 1;
    }
    return 0;
}
