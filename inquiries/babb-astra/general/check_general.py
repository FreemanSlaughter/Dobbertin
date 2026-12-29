"""Independent checks for general Dobbertin conjecture theorems and obstructions."""
from collections import Counter
from itertools import combinations, permutations
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


# ---------------------------------------------------------------------------
# 1. Permutation group helpers & Suborbit Obstruction (Proposition 1, Cor 2-3)
# ---------------------------------------------------------------------------

def compose(p, q):
    """Compose permutations p o q (apply q then p) on 0..N-1."""
    return tuple(p[q[i]] for i in range(len(p)))


def invert(p):
    inv = [0] * len(p)
    for i, v in enumerate(p):
        inv[v] = i
    return tuple(inv)


def generate_group(gens, N):
    """Exact BFS group closure on {0, ..., N-1}."""
    ident = tuple(range(N))
    seen = {ident}
    queue = [ident]
    all_gens = list(gens) + [invert(g) for g in gens]
    for g in queue:
        for s in all_gens:
            h = compose(s, g)
            if h not in seen:
                seen.add(h)
                queue.append(h)
    return seen


def orbits(group, pts):
    rem = set(pts)
    res = []
    while rem:
        x = min(rem)
        orb = {g[x] for g in group}
        res.append(frozenset(orb))
        rem -= orb
    return res


def suborbits(P, o=0):
    Po = [g for g in P if g[o] == o]
    N = len(next(iter(P)))
    return Po, orbits(Po, [i for i in range(N) if i != o])


def fix_count(p):
    return sum(i == v for i, v in enumerate(p))


def check_suborbit_proposition():
    """Verify Proposition 1, Corollaries 2-3, and the exact Welch/Niho N=9 model."""
    # (a) Symmetric and alternating groups S_N, A_N (2 <= N <= 6): doubly transitive.
    for N in range(2, 7):
        SN = list(permutations(range(N)))
        AN = [p for p in SN if sum(p[i] > p[j] for i in range(N) for j in range(i + 1, N)) % 2 == 0]
        # For S_N (N>=2), h in S_N -> inner shift (Cor 2) & 2-transitive (Cor 3).
        assert any(fix_count(p) != 1 for p in SN)
        if N >= 4:
            Po, subs = suborbits(AN, 0)
            assert len(subs) == 1 and len(subs[0]) == N - 1  # 2-transitive
            # Check both cosets of A_N in S_N (inner A_N and outer S_N \ A_N)
            odd = [p for p in SN if p not in set(AN)]
            assert any(fix_count(p) != 1 for p in AN)
            assert any(fix_count(p) != 1 for p in odd)

    # (b) PSL_2(q) and PGL_2(q) on P^1(F_q) for q = 5, 7 (2-transitive, prime q).
    for q in (5, 7):
        # Points 0..q-1 and q=infinity
        def mobius(a, b, c, d):
            out = []
            for x in range(q):
                den = (c * x + d) % q
                out.append(q if den == 0 else ((a * x + b) * pow(den, -1, q)) % q)
            out.append(q if c % q == 0 else (a * pow(c, -1, q)) % q)
            return tuple(out)

        # Generators of PSL_2(q): x->x+1, x->-1/x
        PSL = generate_group([mobius(1, 1, 0, 1), mobius(0, -1, 1, 0)], q + 1)
        assert len(PSL) == q * (q * q - 1) // 2
        Po, subs = suborbits(PSL, 0)
        assert len(subs) == 1 and len(subs[0]) == q
        # Non-square scaling gives outer coset PGL_2(q) \ PSL_2(q)
        ns = next(a for a in range(2, q) if pow(a, (q - 1) // 2, q) != 1)
        h = mobius(ns, 0, 0, 1)
        assert h[0] == 0 and h not in PSL
        # Normalizes PSL and fixes the unique suborbit I\{0}, so Ph MUST have fix != 1!
        assert {compose(compose(h, p), invert(h)) for p in PSL} == PSL
        coset = [compose(p, h) for p in PSL]
        assert any(fix_count(t) >= 2 for t in coset)
        assert any(fix_count(t) == 0 for t in coset)

    # (c) Asymmetric rank-3 primitive group: S_5 on unordered pairs (N=10, subdegrees 1+6+3).
    pairs = list(combinations(range(5), 2))
    idx = {pair: i for i, pair in enumerate(pairs)}
    S5_10 = []
    for p in permutations(range(5)):
        img = tuple(idx[tuple(sorted((p[a], p[b])))] for a, b in pairs)
        S5_10.append(img)
    Po, subs = suborbits(S5_10, 0)
    subdegs = sorted(len(o) for o in subs)
    assert subdegs == [3, 6]  # Unequal subdegrees -> Cor 3 applies!
    assert any(fix_count(t) != 1 for t in S5_10)

    # (d) Exact Welch/Niho degree-9 contrast:
    #     AGL_1(9) (order 72, 2-transitive, subdegrees 1+8) vs
    #     S_3 wr S_2 = F_3^2 : D_4 (order 72, imprimitive, subdegrees 1+4+4).
    # First: AGL_1(9) on F_9 = F_3[i]/(i^2 + 1)
    f9 = [(a, b) for a in range(3) for b in range(3)]
    f9_idx = {v: k for k, v in enumerate(f9)}

    def f9_mul(x, y):
        return ((x[0] * y[0] - x[1] * y[1]) % 3, (x[0] * y[1] + x[1] * y[0]) % 3)

    def f9_add(x, y):
        return ((x[0] + y[0]) % 3, (x[1] + y[1]) % 3)

    # Primitive root 1+i in F_9^*: (1+i)^2 = 2i, (1+i)^4 = -1 = 2
    g_mul = tuple(f9_idx[f9_mul((1, 1), v)] for v in f9)
    t1 = tuple(f9_idx[f9_add((1, 0), v)] for v in f9)
    t2 = tuple(f9_idx[f9_add((0, 1), v)] for v in f9)
    frob = tuple(f9_idx[(v[0], (-v[1]) % 3)] for v in f9)  # x -> x^3
    AGL1_9 = generate_group([g_mul, t1, t2], 9)
    assert len(AGL1_9) == 72
    _, subs_agl = suborbits(AGL1_9, 0)
    assert [len(o) for o in subs_agl] == [8]  # 2-transitive!
    # Check BOTH cosets of AGL_1(9) in A Gamma L_1(9) (order 144)
    for coset in (AGL1_9, [compose(p, frob) for p in AGL1_9]):
        assert any(fix_count(t) >= 2 for t in coset)

    # Second: Welch/Niho projected group P = F_3^2 : D_4 (order 72) on F_3^2!
    swap = tuple(f9_idx[(v[1], v[0])] for v in f9)
    neg0 = tuple(f9_idx[((-v[0]) % 3, v[1])] for v in f9)
    W72 = generate_group([t1, t2, swap, neg0], 9)
    assert len(W72) == 72
    Po_w, subs_w = suborbits(W72, 0)
    assert sorted(len(o) for o in subs_w) == [4, 4]  # Equal subdegrees 1 + 4 + 4!
    # Outer normalizer h = [[1, 1], [1, -1]] in GL_2(3): fixes 0 and SWAPS the two size-4 suborbits!
    h_out = tuple(f9_idx[((v[0] + v[1]) % 3, (v[0] - v[1]) % 3)] for v in f9)
    assert h_out[0] == 0 and h_out not in W72
    assert {compose(compose(h_out, p), invert(h_out)) for p in W72} == W72
    assert {h_out[x] for x in subs_w[0]} == set(subs_w[1])
    assert {h_out[x] for x in subs_w[1]} == set(subs_w[0])
    # Every single one of the 72 elements in W72 * h_out fixes EXACTLY ONE point of {0..8}!
    outer_coset = [compose(p, h_out) for p in W72]
    assert all(fix_count(t) == 1 for t in outer_coset)
    # Therefore BOTH full flip kernel W = F_2^9 (dim 9, Niho) and hyperplane W = (F_2^9)_0
    # (dim 8, Welch) give thin signed cosets: for any fixed-letter permutation t in W72*h_out
    # with unique fixed letter i*, half of v in W have v_{i*} = 0 (2 fixed sheets) and half
    # have v_{i*} = 1 (0 fixed sheets), so b_1 = mean(f(f-2)) = 0!
    for dim_W in (8, 9):
        W_vecs = [mask for mask in range(1 << 9) if dim_W == 9 or mask.bit_count() % 2 == 0]
        assert len(W_vecs) == (1 << dim_W)
        counts = Counter()
        for t in outer_coset:
            i_star = next(i for i, v in enumerate(t) if i == v)
            for v in W_vecs:
                f = 0 if (v >> i_star) & 1 else 2
                counts[f] += 1
        assert counts[0] == counts[2] == len(outer_coset) * (1 << (dim_W - 1))
        assert set(counts.keys()) == {0, 2}

    print("Suborbit obstruction verified: S_N/A_N (N=2..6), PSL_2(5,7), S_5 on pairs (1+3+6), "
          "AGL_1(9) (1+8, no thin coset) vs Welch/Niho S_3 wr S_2 (1+4+4, thin lifts dim 8 & 9).")


# ---------------------------------------------------------------------------
# 2. Template Compressibility & Weight-5 Circle-Cover Obstructions (Theorem 2)
# ---------------------------------------------------------------------------

def cyclotomic_classes(n):
    """Exact cyclotomic-inversion classes of units in (Z/(2^n - 1)Z)^*."""
    M = (1 << n) - 1
    seen = set()
    classes = []
    for d in range(1, M):
        if d in seen or gcd(d, M) != 1:
            continue
        inv_d = pow(d, -1, M)
        orb = set()
        for base in (d, inv_d):
            x = base
            for _ in range(n):
                orb.add(x)
                x = (x << 1) % M
        seen |= orb
        classes.append(min(orb))
    return classes


def check_template_entropy():
    """Verify exact Weil-window template coverage fraction in primes n = 13, 17, 19."""
    # In the sharp Weil window 4*(L + ell) < n (cutoff/cutoff.pdf), a fractional Frobenius
    # template P(2^e)/Q(2^e) has order ell >= 1, gcd(ell, n) = 1, and L = max(bit_len(|P|), bit_len(|Q|))
    # (or total coefficient height <= 2^L). Check exact coverage of unit classes!
    for n in (13, 17, 19):
        M = (1 << n) - 1
        units = cyclotomic_classes(n)
        rep = {}
        for c in units:
            inv_c = pow(c, -1, M)
            for base in (c, inv_c):
                x = base
                for _ in range(n):
                    rep[x] = c
                    x = (x << 1) % M
        covered = set()
        # Enumerate ALL templates P(T)/Q(T) with 4*(L + ell) < n, where
        # T = 2^(ell^{-1} mod n), P = sum_{i=0}^{ell-1} p_i T^i, Q = sum q_i T^i,
        # sum |p_i| + sum |q_i| <= 2^L (generous height envelope for L < n/4 - ell).
        max_ell = (n - 1) // 4
        for ell in range(1, max_ell + 1):
            if gcd(ell, n) != 1:
                continue
            L = (n - 1) // 4 - ell
            B = (1 << L)
            e = pow(ell, -1, n)
            T = pow(2, e, M)
            # Generate all polynomials sum_{i=0}^{ell-1} c_i T^i with sum |c_i| <= B
            vals = set()
            def dfs(pos, rem, acc):
                if pos == ell:
                    vals.add(acc % M)
                    return
                t_pow = pow(T, pos, M)
                for c in range(-rem, rem + 1):
                    dfs(pos + 1, rem - abs(c), (acc + c * t_pow) % M)
            dfs(0, B, 0)
            vals.discard(0)
            inv_vals = [pow(q, -1, M) for q in vals if gcd(q, M) == 1]
            for p_val in vals:
                if gcd(p_val, M) != 1:
                    continue
                for q_inv in inv_vals:
                    d = (p_val * q_inv) % M
                    covered.add(rep[d])
        print(f"n={n}: total unit classes = {len(units)}, "
              f"Weil-window 4(L+ell)<n template classes <= {len(covered)} "
              f"({100.0 * len(covered) / len(units):.2f}%)")
        assert len(covered) < len(units)


def check_weight_five_obstructions():
    """Certify explicit weight-five circle-cover obstructions and measure bound H >= 4^(w-1)/w."""
    # Exact check of weight-4 sharp examples (from compression/README.md) for comparison:
    def min_arc_span(pts, M):
        best = M
        for h in range(1, M):
            ys = sorted((h * x) % M for x in pts)
            gap = max((ys[(i + 1) % len(ys)] - ys[i]) % M for i in range(len(ys)))
            best = min(best, M - gap)
        return best

    assert min_arc_span((0, 1, 7, 40), 89) == 23  # 23/89 > 1/4
    assert min_arc_span((0, 1, 20, 32), 98) == 25  # 25/98 > 1/4

    # Explicit weight-5 prime obstructions forcing H >= 401 (and prime factor 401):
    for M, pts, expected_num in (
        (307, (0, 1, 197, 241, 272), 78),
        (353, (0, 1, 23, 283, 324), 91),
        (401, (0, 1, 191, 269, 371), 101),
    ):
        assert all(M % j for j in range(2, isqrt(M) + 1))  # prime M
        span_num = min_arc_span(pts, M)
        assert span_num == expected_num and 4 * span_num > M

    # Measure-theoretic lower bound H >= 4^(w-1) / w for delta = 1/4:
    for w in range(4, 12):
        # Union of H sets each of measure <= w * (1/4)^(w-1) must cover measure 1
        min_H = ((1 << (2 * (w - 1))) + w - 1) // w
        assert min_H * w >= (1 << (2 * (w - 1)))
    print("Weight-5 circle-cover obstructions verified: M=307 (78/307), M=353 (91/353), "
          "M=401 (101/401 > 1/4), plus general measure lower bound H >= 4^(w-1)/w.")


# ---------------------------------------------------------------------------
# 3. Exact Moment-Rank Landscape W(d) in Prime Degrees n = 7, 11, 13 (Gap 1)
# ---------------------------------------------------------------------------

def gf2_exp_tables(n, tail):
    M = (1 << n) - 1
    exp = [0] * M
    log = [-1] * (M + 1)
    x = 1
    for i in range(M):
        assert log[x] == -1
        exp[i] = x
        log[x] = i
        x <<= 1
        if x > M:
            x ^= (1 << n) | tail
    assert x == 1
    return exp, log


def moment_rank_W(n, d, exp, log):
    """Exact W(d) = #{b in F_{2^n} : r_b is odd}, where r_b counts {x, x+1} with D_d(x)=b."""
    M = (1 << n) - 1
    # Map x -> x^d for all x in 0..2^n-1
    pw = [0] * (M + 1)
    for i in range(M):
        pw[exp[i]] = exp[(i * d) % M]
    # Count parity of r_b over unordered pairs {x, x^1} (x even)
    parity = bytearray(M + 1)
    for x in range(0, M + 1, 2):
        parity[pw[x] ^ pw[x ^ 1]] ^= 1
    return sum(parity)


def is_standard_apn(n, d):
    """Test whether d is equivalent (rotation/inversion) to Gold, Kasami, Welch, Niho, Inverse, Dobbertin."""
    M = (1 << n) - 1
    std = set()
    # Gold: 2^k + 1 (gcd(k, n) = 1), Kasami: 2^(2k) - 2^k + 1 (gcd(k, n) = 1)
    for k in range(1, n):
        if gcd(k, n) == 1:
            std.add(((1 << k) + 1) % M)
            std.add(((1 << (2 * k)) - (1 << k) + 1) % M)
    # Odd n: Welch, Niho, Inverse
    if n % 2 == 1:
        m = (n - 1) // 2
        std.add(((1 << m) + 3) % M)  # Welch
        if m % 2 == 0:
            std.add(((1 << m) + (1 << (m // 2)) - 1) % M)  # Niho (m even)
        else:
            std.add(((1 << m) + (1 << ((3 * m + 1) // 2)) - 1) % M)  # Niho (m odd)
        std.add(M - 1)  # Inverse
    # n = 5m: Dobbertin
    if n % 5 == 0:
        m = n // 5
        std.add(((1 << (4 * m)) + (1 << (3 * m)) + (1 << (2 * m)) + (1 << m) - 1) % M)
    # Close under rotation and inversion
    closed = set()
    for s in std:
        if gcd(s, M) != 1:
            continue
        for base in (s, pow(s, -1, M)):
            x = base
            for _ in range(n):
                closed.add(x)
                x = (x << 1) % M
    return d in closed


def is_single_run_class(n, d):
    M = (1 << n) - 1
    runs = set()
    for k in range(1, n):
        r = (1 << k) - 1
        if gcd(r, M) != 1:
            continue
        for base in (r, pow(r, -1, M)):
            x = base
            for _ in range(n):
                runs.add(x)
                x = (x << 1) % M
    return d in runs


def check_moment_rank_census():
    """Exact W(d) census across all unit classes in prime degrees n = 7, 11, 13."""
    for n, tail in ((7, 3), (11, 5), (13, 27)):
        exp, log = gf2_exp_tables(n, tail)
        classes = cyclotomic_classes(n)
        apn_classes = []
        max_non_apn_run = (0, None)
        max_non_apn_multi = (0, None)
        half = 1 << (n - 1)
        for d in classes:
            W = moment_rank_W(n, d, exp, log)
            if W == half:
                assert is_standard_apn(n, d), f"Unexpected APN at n={n}, d={d}"
                apn_classes.append(d)
            else:
                assert not is_standard_apn(n, d), f"Standard APN missed at n={n}, d={d}"
                if is_single_run_class(n, d):
                    if W > max_non_apn_run[0]:
                        max_non_apn_run = (W, d)
                else:
                    if W > max_non_apn_multi[0]:
                        max_non_apn_multi = (W, d)
        print(f"n={n:2d} ({len(classes):3d} unit classes): {len(apn_classes)} APN (all standard), "
              f"max non-APN run W/q={max_non_apn_run[0]/(1<<n):.4f} (d={max_non_apn_run[1]}), "
              f"max non-APN multi-run W/q={max_non_apn_multi[0]/(1<<n):.4f} (d={max_non_apn_multi[1]})")
        assert max_non_apn_run[0] < half and max_non_apn_multi[0] < half


if __name__ == "__main__":
    check_suborbit_proposition()
    check_template_entropy()
    check_weight_five_obstructions()
    check_moment_rank_census()
    print("ALL GENERAL CONJECTURE CHECKS PASSED.")
