"""Independent checks for lines.tex. Run without optimization."""

import sys
from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt

sys.dont_write_bytecode = True
import bounds

if not __debug__:
    raise SystemExit("Run without -O")


def betti():
    """Expand the Wan–Zhang degree bounds directly and after shifting."""
    count = 0
    for L, S in product(range(1, 19), (3, 5, 7, 15, 51, 155)):
        raw = [1] + [0] * L
        for d, k in ((2, 2 * S), (3, 2 * L)):
            for _ in range(k):
                for i in range(1, L + 1):
                    raw[i] += d * raw[i - 1]
        dom = 4**S * 9**L
        upper = 0
        for j in range(L + 1):
            upper += dom * sum(
                (-1) ** i * comb(2 * S + 2 * L + j, i) * raw[j - i]
                for i in range(j + 1)
            )
            upper -= (j > 0) * (-1) ** j
        shifted = sum(
            2**k * comb(2 * L - 1 + k, k) * comb(2 * S - 1 + j - k, j - k)
            for j in range(L, -1, -2)
            for k in range(j + 1)
        )
        assert upper == dom * shifted + L % 2
        assert upper - 1 <= F(243, 2) ** L * F(144, 25) ** S
        assert F(243, 2) ** 2 < 2**14 and F(144, 25) ** 2 < 2**6
        count += 1
    print("Checked", count, "Betti expansions.")


def prime_above(k):
    for i in range(k + 1, 2 * k):
        if all(i % j for j in range(2, isqrt(i) + 1)):
            return i
    raise ArithmeticError


def normalize(D, c, b):
    H = max(4, D, max(c) - min(c), max(b) - min(b))
    h = gcd(*(t - b[0] for t in b))
    M = bounds.relation_bound(D, c, b)
    ordered = sorted(zip(b, c))
    S = tuple((j - ordered[0][0]) // h for j, v in ordered)
    C = tuple(v - ordered[0][1] for j, v in ordered)
    B = S[-1]
    assert M // h == 2**25 * B**5 * H**2 and M <= 2**25 * H**7
    return H, M // h, S, C


def place(D, c, b):
    """Check each of the four corners of a rational approximation box."""
    H, m, S, C = normalize(D, c, b)
    B = S[-1]
    if S == (0, 1, 2, 3) and all(v == j * C[1] for j, v in zip(S, C)):
        N = 20 * B + 1
        center = F(5 * D, 6) - C[1]
        radius = F(1, 12)
        case = "progression"
    else:
        for orientation in range(2):
            z = max(F(-v, j) for j, v in zip(S[1:], C[1:]))
            gaps = [v + j * z for v, j in zip(C, S)]
            arg = [j for j, x in zip(S[1:], gaps[1:]) if not x]
            if len(arg) == 1:
                N = prime_above(40 * B)
                E = min([F(1)] + [v / ((N + 6) * arg[0]) for v in gaps if v])
                center = z + E / 2
                radius = E / 4
                assert radius >= F(1, 512 * B**3)
                case = ("left", "right")[orientation]
                break
            if B in arg:
                g = gcd(*arg)
                if g == 1:
                    N = 20 * B**2 + 1
                else:
                    l = next(j for j in S[1:] if j not in arg)
                    N = 2 * g * (10 * B**2 * l + 1) + l
                assert N <= 24 * B**4
                center = F(2 * H + 2)
                radius = F(1, 2)
                case = "tied"
                break
            S = tuple(B - j for j in reversed(S))
            C = tuple(v - C[-1] for v in reversed(C))
        else:
            raise AssertionError
    assert abs(center) <= 3 * H and N > 20 * B
    assert m > max(1024, N, D, 480 * N * B * H**2 / radius)
    scale = 14 * D + 6 * max(v + j * center for v, j in zip(C, S))
    alpha = F(1, 2 * N * scale)
    assert alpha > F(1, 60 * N * B * H)
    for e, f in product((-1, 1), repeat=2):
        x = alpha + F(e, m)
        y = alpha * center + F(f, m)
        assert 0 < x < 1 and abs(y / x - center) < radius
        us = [N * (v * x + j * y) for v, j in zip(C, S)]
        L = D * N * x
        assert min(us[1:]) > 0 and 14 * L + 6 * max(us) < 1
        if case == "tied":
            assert us == sorted(set(us))
        elif case == "progression":
            assert max(us[1], 3 * L - us[3]) < L
        else:
            assert sorted(us)[2] > (N + 5) * min(us[1:])
    return case


def geometry():
    assert 480 * 80 * 512 < 2**25 and 480 * 24 * 12 < 2**25
    assert 2 * 16384**2 == 2**29 and 2**25 * (2**30) ** 7 == 2**235
    assert 26 * 24 < 2**25
    counts = {}
    for B in range(3, 12):
        for a, b in combinations(range(1, B), 2):
            for c, d, e in product((-3, 0, 3), repeat=3):
                case = place(
                    5, (2 + c, 2 + e, 2, 2 + d), (3 * a - 3, 3 * B - 3, -3, 3 * b - 3)
                )
                counts[case] = counts.get(case, 0) + 1
    assert set(counts) == {"left", "right", "tied", "progression"}
    print("Checked all four corners of the approximation boxes.", counts)


def routes():
    """Check both residue choices and the semigroup argument."""
    total = 0
    for B in range(3, 36):
        for a, b in combinations(range(1, B), 2):
            if gcd(a, b, B) != 1:
                continue
            for J in ((a, B), (b, B), (a, b, B)):
                g = gcd(*J)
                if g > 1:
                    l = a + b - J[0]
                    t = g * (10 * B * B * l + 1)
                    N = 2 * t + l
                else:
                    t = 10 * B * B
                    N = 2 * t + 1
                assert gcd(t, N) == 1 and N > 20 * B
                # Shortest available sum in each residue modulo B.
                mins = {0: 0}
                for _ in range(B // g):
                    for x in list(mins.values()):
                        for j in J:
                            y = x + j
                            r = y % B
                            mins[r] = min(mins.get(r, y), y)
                assert set(mins) == set(range(0, B, g))
                assert max(mins.values()) <= (B // g - 1) * B
                for w in (t, N - t):
                    r = w - (l if g > 1 and w != t else B)
                    assert r % g == 0 and r - B >= mins[(r - B) % B]
                    assert all((w - j) % g != 0 or w - j >= r for j in (a, b, B))
                    assert min(w, N - w) > 6 * B
                    total += 1
    print("Checked", total, "terminal choices.")


# A direct test of the entire transformed Jacobian, including the extra
# zero-exponent entries that the tight-matching lemma permits us to discard.
# We use ordinary binary-field arithmetic in F_(2^13), with generator X.
M = (1 << 13) - 1
powers = [1]
for _ in range(M - 1):
    x = 2 * powers[-1]
    if x > M:
        x ^= (1 << 13) + 27
    powers.append(x)
logs = {x: i for i, x in enumerate(powers)}
assert len(logs) == M and 0 not in logs and powers[-1] == ((1 << 13) + 27) // 2


def times(x, y):
    return powers[(logs[x] + logs[y]) % M] if x and y else 0


def sqpow(x, j):
    return powers[((1 << (j % 13)) * logs[x]) % M] if x else 0


def full_rank(rows):
    pivots = {}
    for r in rows:
        while r:
            k = min(r)
            if k not in pivots:
                pivots[k] = r
                break
            p = pivots[k]
            z = powers[(logs[r[k]] - logs[p[k]]) % M]
            for j, w in p.items():
                value = r.get(j, 0) ^ times(z, w)
                if value:
                    r[j] = value
                else:
                    r.pop(j, None)
        if not r:
            return False
    return True


def test_chart(S, C, N, L, w, scale, R, unique, seed):
    """Build an intersection point by solving all torus constraints.

    The activated label is w and the class being added is label zero.
    Heights and coordinate powers are kept integral by using L as scale.
    """
    B = S[-1]
    assert L % N == 0 and L % scale == 0 and L // scale % N == 0 and R % N == 1
    U = [c * (L // scale) + s * R for s, c in zip(S, C)]
    assert all(u % N == s for s, u in zip(S, U))
    top = [0] * N
    if unique:
        u = min(U[1:])
        step = S[U.index(u)]
        assert min(set(U) - {u, 0}) > (N + 5) * u
        r = 0
        path = []
        while (w - r) % N not in S:
            path.append(r)
            r = (r + step) % N
            assert len(path) < N
        for j, d in enumerate(reversed(path), 1):
            top[d] = j * u
    else:
        assert U == sorted(set(U))
        d = min(F(u, s) for u, s in zip(U[1:], S[1:]))
        J = [s for s, u in zip(S[1:], U[1:]) if u == d * s]
        g = gcd(*J)
        r = w - max(s for s in S if (w - s) % g == 0)
        for j in range(r):
            top[j] = d * (r - j)
    top[w] = min(U[1:])
    heights = [int((i + top[i % N]) // L) for i in range(L)]
    equations = {}
    for v in range(L):
        t = v % N
        if t not in (0, w):
            continue
        for k, u in enumerate(U):
            eq = {}
            for j, b in enumerate(U):
                if k != j:
                    e, i = divmod(v + b - u, L)
                    eq[i] = pow(2, e, M)
            h = min(eq, key=lambda i: (i % N - t + B) % N)
            assert h not in equations
            equations[h] = eq
    # Actual multiplicative data.  All pivots are powers of two, so
    # solutions lie in the reduced identity torus.
    z = {}

    def fill(i):
        if i not in z:
            if i in equations:
                eq = equations[i]
                rhs = sum(m * fill(j) for j, m in eq.items() if j != i)
                z[i] = (-rhs * pow(eq[i], -1, M)) % M
            else:
                z[i] = ((i + 37 * seed) ** 3 + seed * 13 * i + 1) % M
        return z[i]

    coords = []
    for i, k in enumerate(heights):
        x = powers[fill(i)]
        y = powers[(5 * i + 3 * seed + 421) % M] if i % N == w else 0
        coords.append(tuple(sqpow(a, -k) for a in (1, x, 1 ^ y, x ^ y)))
    rows = []
    for i in range(L):
        sites = []
        for u in U:
            q, j = divmod(i + u, L)
            e = heights[j] + q - heights[i]
            assert e >= 0
            sites.append((j, e, [sqpow(x, e) for x in coords[j]]))
        value = 0
        for f in range(4):
            m = 1
            for j, e, p in sites:
                m = times(m, p[f])
            value ^= m
        assert not value
        row = {}
        for j, e, p in sites:
            if e:
                continue
            for r in (1, 2):
                val = 0
                for f in (r, 3):
                    m = 1
                    for k, _, a in sites:
                        if k != j:
                            m = times(m, a[f])
                    val ^= m
                if val:
                    row[2 * j + r] = val
        rows.append(row)
    return full_rank(rows)


def jacobians():
    # Full row systems in modest label periods, both directions in every case.
    cases = [
        ((0, 1, 3, 5), (0, 4, 0, 5), 211, 2, 89, True),
        ((0, 1, 2, 5), (0, 0, 5, 3), 211, 2, 82, True),
        ((0, 1, 2, 4), (0, 0, 0, 0), 321, 2, 160, False),
        ((0, 2, 3, 5), (0, 0, 0, 0), 501, 1, 250, False),
        ((0, 2, 3, 4), (0, 0, 1, 0), 167, 2, 82, False),
        ((0, 1, 3, 6), (0, 1, 0, 0), 241, 3, 120, False),
        ((0, 1, 4, 5), (0, 0, 1, 0), 501, 2, 250, False),
    ]
    tested = 0
    for S, C, N, D, t, unique in cases:
        L = D * N
        assert gcd(t, N) == 1 and min(t, N - t) > 6 * S[-1]
        for w in (t, N - t):
            R = 1 if unique else L + 1
            assert any(
                test_chart(S, C, N, L, w, D, R, unique, k) for k in range(1, 64)
            ), (S, C, w)
            tested += 1
    print("Full binary-field Jacobians of rank equal to the row count:", tested)


if __name__ == "__main__":
    betti()
    geometry()
    routes()
    jacobians()
