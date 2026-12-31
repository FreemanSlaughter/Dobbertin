"""Exact degree, volume and orbit checks for the fiber square bound."""

import re
from fractions import Fraction as F
from itertools import combinations, pairwise, permutations, product
from math import comb, factorial, gcd, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")


def determinant(matrix):
    # Fraction-free elimination, including possible row exchanges.
    A = [list(row) for row in matrix]
    prev = sign = 1
    n = len(A)
    for i in range(n - 1):
        if not A[i][i]:
            for j in range(i + 1, n):
                if A[j][i]:
                    A[i], A[j] = A[j], A[i]
                    sign = -sign
                    break
            else:
                return 0
        for j in range(i + 1, n):
            for h in range(i + 1, n):
                A[j][h], r = divmod(A[j][h] * A[i][i] - A[j][i] * A[i][h], prev)
                assert not r
        prev = A[i][i]
    return sign * A[-1][-1]


def diameter_volume():
    # Subdivide by all possible orders of 0,x,y,z.
    volume = F(0)
    for order in permutations(range(4)):
        M = []
        for a, b in pairwise(order):
            M.append([int(b == j) - int(a == j) for j in range(1, 4)])
        value = abs(determinant(M))
        assert value == 1
        volume += F(1, factorial(3) * value)
    assert volume == 4
    return volume


def thresholds():
    source = Path(__file__).with_name("count.tex").read_text()
    tab = source.split(r"\midrule")[1].split(r"\bottomrule")[0]
    rows = re.findall(r"([n0-9]+)&(\d+)&(\d+)&(\d+)&(\d+)", tab)
    assert len(rows) == 7
    volume = diameter_volume()
    checked = []
    for p, start, h, a, length in rows:
        n0 = int(start)
        cutoff = n0 if p == "n" else int(p)
        A, L = F(int(a), 10000), F(int(length), 10000)
        t = F(1, int(h))
        assert 0 < t < F(1, 2)
        for base, constant in ((3 / t / (1 - 2 * t), A), (4 / (1 - t) ** 2, L)):
            power = constant * 10000
            assert power.denominator == 1
            assert base.numerator**20000 < (base.denominator**20000 << int(power))
        # Integrate the cubic by its coefficients, normalized by n^3.
        limit = min(F(cutoff), n0 / A)
        ratio = (
            2
            * volume
            / L**3
            * sum(
                comb(3, i) * (-A / n0) ** i * limit ** (i + 1) / (i + 1)
                for i in range(4)
            )
        )
        assert ratio > 16
        assert ratio == 2 * n0 / (A * L**3) * (1 - max(0, 1 - A * cutoff / n0) ** 4)
        if p == "n":
            assert n0 - 1 <= 8 * A * L**3 < n0
        else:
            assert A * cutoff < n0
            assert all(cutoff % r for r in range(2, cutoff))
        checked.append((p, n0))
    assert checked == [
        ("n", 7687),
        ("157", 157**2),
        ("151", 29359),
        ("149", 31910),
        ("139", 59796),
        ("137", 73379),
        ("131", 234984),
    ]
    print(
        "Seven rational volume tests, fourteen powers and 24 diameter simplices passed."
    )


def betti():
    tests = 0
    for e, s, w in product(
        range(1, 25), (2, 3, 4, 6, 9, 13, 24, 35, 60, 88, 129), range(3, 10)
    ):
        if w > s + 1:
            continue
        m = w - 1
        ds = [2] * (2 * s) + [m] * e
        r = len(ds)
        h = [1] + [0] * e
        for b in ds:
            for i in range(1, e + 1):
                h[i] += b * h[i - 1]
        wz = 0
        for j in range(e + 1):
            value = sum((-1) ** u * comb(r + j, u) * h[j - u] for u in range(j + 1))
            wz += prod(ds) * value - (j > 0) * (-1) ** j
        shifted = sum(
            comb(i + 2 * s - 1, i) * comb(e + j - i - 1, j - i) * (m - 1) ** (j - i)
            for j in range(e, -1, -2)
            for i in range(j + 1)
        )
        B = 4**s * m**e * shifted
        assert wz == B + e % 2
        if w == 4:
            for k in (4, 20, 152, 156, 1804):
                t = F(1, k)
                assert B <= (3 / t / (1 - 2 * t)) ** e * (4 / (1 - t) ** 2) ** s
        tests += 1
    print(f"{tests} Wan–Zhang series bounds matched.")


def monomials():
    cases = 0
    even = 0
    for e in range(1, 15):
        for u in combinations(range(1, 14), 3):
            M = [[0] * e for _ in range(e)]
            for i in range(e):
                for a in u:
                    t, j = divmod(a + i, e)
                    M[i][j] += 1 << t
            det = determinant(M)
            assert det
            even += int(det % 2 == 0)
            cases += 1
    assert even
    print(f"{cases} invertible monomial matrices including {even} even determinants.")


def patterns():
    # A fixed component would specify rotation-invariant H-zero sets
    # on both lists and a rotation-invariant zero or one set on one.
    cases = 0
    for e in range(1, 13):
        full = (1 << e) - 1
        for n in range(1, e + 1):
            if gcd(n, e) != 1:
                continue

            def rotate(mask, n=n, e=e):
                return (mask >> n) | ((mask & ((1 << n) - 1)) << (e - n))

            invariant = [mask for mask in range(1, full + 1) if rotate(mask) == mask]
            assert invariant == [full]
            # The forced constant list has H_i=1, for either constant.
            for x, w in product((0, 1), range(3, 12)):
                assert x ** (w - 1) ^ (1 - x) ** (w - 1) == 1
            cases += 1
    print(f"{cases} coprime rotations have no invariant boundary pattern.")


if __name__ == "__main__":
    thresholds()
    betti()
    monomials()
    patterns()
