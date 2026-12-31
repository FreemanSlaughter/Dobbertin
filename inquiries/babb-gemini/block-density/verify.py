"""Integer checks for Binary rank for two signed blocks. Standard library only."""

import re
from collections import Counter
from fractions import Fraction as F
from itertools import pairwise, permutations
from math import comb, factorial, gcd, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

PAPER = Path(__file__).with_name("rank.tex").read_text(encoding="utf-8")


def models():
    """Enumerate both sign cosets, both flip cosets, and split sheet orbits."""
    total = 0
    for b in range(5, 9):
        letters = range(b)
        hist = Counter()
        for p in permutations(letters):
            parity = sum(p[i] > p[j] for i in letters for j in range(i)) % 2
            mask = sum(1 << i for i in letters if p[i] == i)
            hist[parity, mask] += 1
        data = Counter()
        for (sign, mask), count in hist.items():
            for flips in range(1 << b):
                r = (mask & ~flips).bit_count()
                data[sign, flips.bit_count() % 2, r] += count
                total += count
            # The two components on sheets are preserved or exchanged.
            data[sign, 2, mask.bit_count()] += count
            data[sign, 2, 0] += count
        for s in (0, 1):
            for h in (0, 1, 2):
                nums = [data[s, h, j] for j in range(b + 1)]
                norm = factorial(b) * (1 if h == 2 else 1 << (b - 2))
                assert sum(nums) == norm
                for j in range(1, b - 1):
                    got = (
                        sum(c * comb(r, j) for r, c in enumerate(nums))
                        * (1 << j)
                        * factorial(j)
                    )
                    assert got == norm * (1 if h < 2 else 1 << (j - 1))

    rows = {
        3: (F(1, 3), F(1, 3)),
        5: (F(19, 60), F(7, 30)),
        9: (F(28673, 90720), F(613, 2835)),
    }
    for v in range(1, 34, 2):
        values = tuple(
            sum(
                F((-1) ** (j - 1) * w ** (j - 1), 2 * factorial(j))
                for j in range(1, v + 1)
            )
            for w in [1, 2]
        )
        assert values[0] >= values[1]
        if v in rows:
            assert rows[v] == values
        for r in range(256):
            got = sum((-2) ** (j - 1) * comb(r, j) for j in range(1, v + 1))
            assert got >= r % 2 and (r > v or got == r % 2)
    print(
        f"Checked {total:,} permutations with flips, both split actions and parity truncations."
    )


def low(x):
    return x & -x


def positive(A, B, L, q):
    c = low(A - 1)
    r = gcd(A - 1, B)
    P = (2 * B) ** L
    S = sum(A**i * (2 * B) ** (L - i - 1) for i in range(L))
    assert S * (2 * B - A) == P - A**L
    correction = (q == c) * q * r * max(A - B, 0)
    error = (A - 1 == c * B) * (c * A**L + q * P)
    return (
        q * (B * (P - 2 * B**L) - (B + 1) ** L)
        + (A - 3) * A**L
        + P
        - (4 * B - 2) * S
        - (r - 1) * min(c * A ** (L - 1), q * (B + 1) ** (L - 1))
        - correction
        - error
    )


def triangle(B, L):
    return B * ((2 * B) ** L - 2 * B**L) - 2 * B * (B + 1) ** (L - 1) - B * (B - 1)


def small(B, L, side):
    U = 2 * B
    A = U + side
    S = (A**L - U**L) // side
    if side < 0:
        return 2 * triangle(B, L) + U**L - (4 * B - 2) * S
    return (
        2 * (B * (U**L - 2 * B**L) - (B + 1) ** L)
        + (A - 5) * A**L
        - (4 * B - 2) * S
        - 2 * (B - 1) * A ** (L - 1)
        - 2 * B * (B + 1)
        + 4 * B**L
    )


def constants():
    assert (positive(3, 3, 2, 2), positive(5, 3, 2, 2)) == (22, 52)
    assert positive(9, 3, 2, 8) == 628
    for q in (8, 16, 32, 64):
        assert positive(9, 3, 2, q) == 38 * q + 372 - 48 * (q == 8)
    assert 6**3 + F(8, 3) * 9**3 - 162 > 16 * 8 + 60
    for B, init, slope in ((3, 3538, 3146), (5, 69402, 42454)):
        assert positive(3, B, 4, 2) == init
        assert positive(3, B, 4, 4) == init + 2 * slope
    for L, side, start, w in (
        (2, -1, 5, 98),
        (2, 1, 3, 28),
        (3, -1, 3, 74),
        (3, 1, 3, 148),
    ):
        # All four polynomials have degree at most four.
        p = [small(start + i, L, side) for i in range(6)]
        assert p[0] == w
        while len(p) > 1:
            p = [y - x for x, y in pairwise(p)]
            assert p[0] >= 0
        assert p == [0]

    def K(B, t):
        A = 2 * B + 3 + t
        return (t + F(2 * B + 2, 3)) * A - B * (A - B)

    assert (K(3, 0), K(3, 2), K(7, 0)) == (6, F(82, 3), F(62, 3))

    for B in range(3, 128):
        for t in range(40):
            assert K(B, t) < min(K(B + 1, t), K(B, t + 1))
        if B >= 7:
            assert (2 * B - 2) * B * B > 16 * (B + 1) + 60
        if B >= 23:
            assert (2 * B - 10) * B * B > 3 * (16 * (B + 1) + 60)
        for L in range(2, 16):
            P = (2 * B) ** L
            assert 18 * (B * (P - 2 * B**L) - (B + 1) ** L - P) >= P
            if B >= 5:
                assert triangle(B, L) >= 2 * B**3 - 3 * B**2 - B >= 170
                assert (
                    4 * triangle(B, L) + P - (4 * B - 2) * (P - (2 * B - 1) ** L) > 20
                )
    return K


def paths():
    K = constants()
    tests = 0
    for B in range(3, 66, 2):
        U = 2 * B
        for A in range(3, 68, 2):
            g = gcd(A, B)
            c, d = low(A - 1), low(B + 1)
            for L in range(2, 10):
                D, P, G = A**L, U**L, B**L
                # Count the extra places from the six types separately.
                places = (
                    g * U ** (L - 1)
                    + (B - 1) * sum(U ** (L - 1 - i) for i in range(2))
                    + 2 * g**L
                    + 1
                )
                assert places >= 23
                gon = min(A ** (L - 1), (B - 1) // 2 * min(A, U) ** (L - 2))
                if L >= 5:
                    assert gon >= 27
                if L == 4:
                    assert (gon <= 18) == (A == 3 and B in (3, 5))
                for u in range(1, 9):
                    if gcd(L + 1, u) != 1:
                        continue
                    tests += 2
                    q = 1 << u
                    J = min(q, d)
                    rev = (
                        B * P
                        - 2 * (B + 1) * G
                        + q * ((A - 1) * D - (g - 1) * (D // A) - g * max(0, A - B))
                    )

                    if B + 1 == d * A:
                        rev -= q * D + d * P
                        assert 3 * rev >= (2 * B - 10) * B**2
                    else:
                        assert rev >= (2 * B - 2) * B**2
                    assert rev >= 9 * q and rev + places > 40
                    if J >= 8:
                        assert rev > 16 * J + 60
                    J = min(q, c)
                    pos = positive(A, B, L, q)
                    if A >= U + 3:
                        assert pos >= P + (D if A == c * B + 1 else K(B, A - U - 3) * A)
                    if J >= 4:
                        assert pos > 4 * (J + 1) and pos + places > 40
                        if J >= 8:
                            assert pos > 16 * J + 60
                    elif L < 4:
                        if A == U + 1:
                            pos += P + 4 * G
                        assert pos >= 22 and pos + places > 40
                    else:
                        assert gon > 18 or pos + places > 40
    print(
        f"Checked the short polynomials, exceptional substitutions and {tests:,} signed settings."
    )


def betti(l, u, H, j):
    z = 8 * H * max(1, F(j, 3))

    def factor(d):
        assert d <= z
        return F(d) / (1 - F(d - 1) / z)

    return (
        l
        + 1
        + z**l
        * factor(2) ** (j * u)
        * factor(3 * H - 1) ** ((j - 1) * l)
        * factor(j * (H + 2) + 1) ** l
    )


def series():
    n = 0
    for l in range(3, 14):
        for u in range(1, 11):
            if gcd(l, u) != 1:
                continue
            for H in (6, 8, 10, 12, 32, 62, 126, 254):
                last = 0
                for j in (1, 2, 3, 5, 9, 13):
                    # Compute the homogeneous sums by multiplication of
                    # the three grouped negative-binomial series.
                    p = [1] + [0] * l
                    product = 1
                    k = j * (H + 2) + 1

                    for d, m in ((2, j * u), (3 * H - 1, (j - 1) * l), (k, l)):
                        if not m:
                            continue
                        product *= d**m
                        coeff = [
                            comb(m + i - 1, i) * (d - 1) ** i for i in range(l + 1)
                        ]
                        p = [
                            sum(p[a] * coeff[i - a] for a in range(i + 1))
                            for i in range(l + 1)
                        ]
                    b = betti(l, u, H, j)
                    assert l + 1 + product * sum(p) <= b
                    if j <= 3:
                        assert b > last
                        last = b
                    if j == 3:
                        assert 1 + (2 * H) ** l * (1 << u) < 2 * b
                        assert (b - l - 1) ** 8 < (1536 * H**4) ** (8 * l) * (
                            1 << (25 * u)
                        )
                    n += 1
    print(f"Verified {n:,} complete-intersection degree series.")


def prime(x):
    return x >= 2 and all(x % p for p in range(2, isqrt(x) + 1))


def geometry():
    assert 1536 * 6**4 > 2**20
    assert 8 * F(24, 5) ** 2 * F(25, 3) == 1536
    assert F(96, 47) ** 24 < 2**25
    assert F(1, 3) + F(5, 6 * 64) + F(1, 4096) < F(35, 100) < F(39, 100)
    Q = 2**17
    assert ((5 - 12 * F(39, 100)) * Q - 1) ** 2 > 110**2 * Q

    # Side height 4 alpha, horizontal radius (n/2 - 7 - 25|r|/8)/alpha.
    # The area minus the required 4n is affine in alpha and n-27alpha.
    def excess(a, d):
        n = 27 * a + d
        radius = F(n, 2) - 7
        cut = 4 * a
        assert radius > F(25, 8) * cut
        return 4 * (cut * radius - F(25, 16) * cut**2) / a - 4 * n

    for a in (20, 21, 33):
        for d in (0, 1, 3):
            assert excess(a, d) == 8 * a + 4 * d - 112 > 0
    lines = PAPER.split("The first prime at or")[1].split(r"\end{array}")[0]
    arrays = [
        list(map(int, re.findall(r"\d+", r.split("&", 1)[1])))
        for r in lines.splitlines()
        if "&" in r
    ]
    assert len(arrays) == 3 and all(len(r) == 8 for r in arrays)
    return list(zip(*arrays))


def positions():
    from csv import reader

    with Path(__file__).with_name("positions.csv").open() as f:
        fields, *rows = reader(f)
    assert fields == ["H", "n", "t", "h", "r"]
    table = {}
    for row in rows:
        H, n, t, h, r = map(int, row)
        assert (H, n, t) not in table and 0 <= t < n
        assert 3 <= h < n and 0 < abs(r) < n and gcd(h, n) == gcd(h, r) == 1
        assert (h * t - r) % n == 0
        assert (h * (t if r > 0 else n - t) - abs(r)) % n == 0
        B = betti(h, abs(r), H, 3)
        assert (64 * B) ** 2 < 1 << n
        table[H, n, t] = (h, r)
    for H, lo, cut in geometry():
        x = 1536 * H**4
        assert (1 << (lo - 1)) < x**27 < 1 << lo
        assert (1 << (cut - 1)) < x**4 < 1 << cut
        n = lo
        while not prime(n):
            n += 1
        # Enumerate possible lattice vectors, recovering t by modular division.
        choices = set()
        for u in range(1, cut):
            for h in range(3, n):
                if (x ** (8 * h) << (25 * u)) >= (1 << (4 * n - 56)):
                    break
                if gcd(h, u) == 1:
                    for r in (-u, u):
                        choices.add((r * pow(h, -1, n) % n, h, r))

        covered = 0
        for t in range(n):
            if min(t, n - t, abs(2 * t - n)) >= cut:
                h, r = table.pop((H, n, t))
                assert (t, h, r) in choices
                covered += 1
        print(f"H={H:3d} n={n:4d} D>={cut:3d} covers {covered:4d} positions")
    assert not table and len(rows) == 3638
    print(f"All {len(rows):,} lattice certificates satisfy the rational rank bound.")


if __name__ == "__main__":
    models()
    paths()
    series()
    positions()
