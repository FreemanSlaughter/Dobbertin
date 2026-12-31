#!/usr/bin/env python3
"""Check all finite cases by direct field arithmetic. No search code is used."""

import csv
import sys
from array import array
from functools import cache
from math import comb, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Use Python without -O")
HERE = Path(__file__).resolve().parent
SIGN = -1
# (Betti bound, first guaranteed dimension, number of witnesses, APN dimensions)
TABLE = {
    5: (200200, 36, 15, [5, 7]),
    7: (1096620, 41, 16, [5, 7, 13]),
    9: (3890592, 44, 19, [5, 7]),
    11: (10675588, 47, 18, [3, 5, 9, 11]),
    13: (24713208, 50, 23, [5]),
    15: (50694300, 52, 20, [3, 5, 7, 9, 17]),
    17: (95000080, 54, 23, [3, 5, 9]),
    19: (165963252, 55, 24, [5, 7]),
    21: (274129128, 57, 25, [5, 7]),
    23: (432516748, 58, 27, [5]),
    25: (656880000, 59, 24, [3, 5, 7, 11]),
    27: (965968740, 60, 28, [7]),
    29: (1381789912, 61, 28, [3]),
    31: (1929868668, 62, 25, [3, 7, 9, 11, 21]),
}
TAILS = {3: 3, 5: 5, 7: 3, 9: 3, 11: 5, 13: 27, 17: 9, 21: 5}


def betti(degrees, dim):
    """Compute Wan-Zhang 4.2.1(ii) directly from N and M, also by the shifted series."""
    r = len(degrees)

    def h(values):
        series = [1] + [0] * dim
        for v in values:
            for i in range(1, dim + 1):
                series[i] += v * series[i - 1]
        return series

    ordinary = h(degrees)
    shifted = h([v - 1 for v in degrees])
    B = 0
    for j in range(dim + 1):
        N = prod(degrees) * sum((-1) ** i * comb(r + j, i) * ordinary[j - i] for i in range(j + 1))
        B += N - ((-1) ** j if j else 0)
    assert B == prod(degrees) * sum(shifted[dim::-2]) + dim % 2
    return B


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def gcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def mul(a, b, f):
    z = 0
    while b:
        bit = b & -b
        z ^= a << (bit.bit_length() - 1)
        b ^= bit
    return rem(z, f)


@cache
def field(n, tail):
    assert 0 < tail < 1 << n
    f = (1 << n) | tail
    z = 2
    for i in range(1, n + 1):
        z = mul(z, z, f)
        if i < n and n % i == 0:
            assert gcd(f, z ^ 2) == 1
    assert z == 2
    return f


def power(x, d, f):
    z = 1
    for bit in bin(d)[2:]:
        z = mul(z, z, f)
        if bit == "1":
            z = mul(z, x, f)
    return z


def exponent(m, n):
    sigma = 1 << ((n + 1) // 2)
    return m + sigma if SIGN == 1 else 1 + m * sigma


def full_test(m, n):
    q = 1 << n
    f = field(n, TAILS[n])
    d = exponent(m, n)
    # Fill a power table along the T-cycle when T is primitive.
    values = array("I", [0]) * q
    a, b, g = 1, 1, power(2, d, f)
    for i in range(q - 1):
        if i and a == 1:
            values = array("I", (power(x, d, f) for x in range(q)))
            break
        values[a] = b
        a <<= 1
        if a >= q:
            a ^= f
        b = mul(b, g, f)
    seen = bytearray(q)
    for x in range(0, q, 2):
        v = values[x] ^ values[x + 1]
        assert not seen[v], (m, n, x)
        seen[v] = 1
    assert sum(seen) == q // 2


def welch():
    """Rational identities over F2(X,Y) using monomial sets and cross products."""

    class P(frozenset):
        def __add__(s, t):
            return P(s.symmetric_difference(c(t)))

        __radd__ = __add__

        def __mul__(s, t):
            ans = set()
            for i, j in s:
                for k, l in c(t):
                    ans.symmetric_difference_update([(i + k, j + l)])
            return P(ans)

        __rmul__ = __mul__

        def __pow__(s, r):
            t = c(1)
            for _ in range(r):
                t = t * s
            return t

        def __truediv__(s, t):
            return Q(s, c(t))

    def c(t):
        return t if type(t) == P else P([(0, 0)] if t else [])

    def q(t):
        return t if type(t) == Q else Q(c(t), c(1))

    class Q:
        def __init__(s, n, d):
            assert d
            s.n, s.d = n, d

        def __add__(s, t):
            t = q(t)
            return Q(s.n * t.d + s.d * t.n, s.d * t.d)

        __radd__ = __add__

        def __mul__(s, t):
            t = q(t)
            return Q(s.n * t.n, s.d * t.d)

        __rmul__ = __mul__

        def __eq__(s, t):
            t = q(t)
            return s.n * t.d == s.d * t.n

        def __pow__(s, r):
            return Q(s.n**r, s.d**r)

    x, y = P([(1, 0)]), P([(0, 1)])
    p = lambda x: 1 + x + x**2

    def rows(x, y):
        v1 = (x + y) / ((1 + x) * p(y))
        u1 = (1 + y * y) / (p(y) * (1 + x * x))
        v2 = (1 + x * x) / (p(x) * (1 + y))
        u2 = (y + x * x) / ((1 + y) * p(x * x))
        return [(v1, u1), (v2, u2)]

    for (v, u), (vd, ud) in zip(rows(x, y), rows(y, x * x)[::-1]):
        assert u * (1 + x**3) + v * (1 + x * y) + (1 + x) == 0
        assert u * (1 + x * x * y) + v * v * (1 + y**3) + (1 + y) == 0
        assert u == vd and v**2 == ud
    (v, u), (w, t) = rows(x, y)
    assert v != w
    assert v + w == ((1 + x**2 * y) * (1 + x * y)) / ((1 + x**3) * (1 + y**3))
    assert v * w == ((x + y) * (1 + x**2)) / ((1 + x**3) * (1 + y**3))
    assert v + u == (1 + x + x * x + y + x * y + y * y) / ((1 + x * x) * p(y))
    assert u * x * x + v * y == (x * x * p(y) + x * (y + y * y) + y * y) / ((1 + x * x) * p(y))
    print("Welch equations, product and sum, shift and both AS identities checked.")


def verify():
    with (HERE / "witnesses.csv").open(newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == ["m", "n", "tail", "x", "y"]
        rows = [tuple(map(int, row)) for row in rows]
    if sys.argv[1:] == ["--tasks"]:
        for m, n, tail, x, y in rows:
            print(m, n, tail, SIGN)
        return
    assert len(sys.argv) == 1
    welch()
    todo = []
    assert list(TABLE) == list(range(3 if SIGN > 0 else 5, 32, 2))
    for m, (B, N, count, good) in TABLE.items():
        deg = [m, m + 1, 3, 3] if SIGN > 0 else [m, 2 * m, 2 * m + 1]
        assert B == betti(deg, 2)
        assert 2 ** (N - 1) <= (B - 1) ** 2 < 2**N
        assert sorted(set(good)) == good and set(good) <= set(range(3, N, 2))
        for n in good:
            full_test(m, n)
        if SIGN > 0 and m in (7, 11):
            h = m + 1
            coarse = 3 + 3**12 * (2 * h) ** 4 * (4 * h + 14) ** 4
            N = (coarse * coarse).bit_length()
            assert N == {7: 115, 11: 123}[m]
        missing = [(m, n) for n in range(3, N, 2) if n not in good]
        assert len(missing) == count
        todo += missing
    assert [(m, n) for m, n, *_ in rows] == todo
    for m, n, tail, x, y in rows:
        f = field(n, tail)
        assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
        d = exponent(m, n)
        assert power(x, d, f) ^ power(x ^ 1, d, f) == power(y, d, f) ^ power(y ^ 1, d, f)
    print(
        f"Checked {len(TABLE)} bounds, {sum(len(t[3]) for t in TABLE.values())} "
        f"exhaustive positive cases and {len(rows)} distinct witnesses."
    )


if __name__ == "__main__":
    verify()
