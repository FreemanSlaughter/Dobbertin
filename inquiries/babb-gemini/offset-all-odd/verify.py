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
SIGN = 1
# (Betti bound, first guaranteed dimension, number of witnesses, APN dimensions)
TABLE = {
    3: (5616, 25, 10, [5]),
    5: (29700, 30, 13, [5]),
    7: (96768, 34, 54, [5, 7]),
    9: (241380, 36, 15, [3, 5]),
    11: (508464, 38, 58, [5, 7]),
    13: (953316, 40, 16, [3, 5, 7]),
    15: (1641600, 42, 17, [3, 5, 9]),
    17: (2649348, 43, 18, [5, 7]),
    19: (4062960, 44, 19, [5, 7]),
    21: (5979204, 46, 21, [5]),
    23: (8505216, 47, 20, [3, 7]),
    25: (11758500, 47, 22, []),
    27: (15866928, 48, 20, [3, 7, 9]),
    29: (20968740, 49, 20, [3, 5, 7]),
    31: (27212544, 50, 23, [11]),
}
TAILS = {3: 3, 5: 5, 7: 3, 9: 3, 11: 5}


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


def product(a, b):
    out = 0
    while a:
        bit = a & -a
        a ^= bit
        out ^= b << (bit.bit_length() - 1)
    return out


def poly_power(z, m):
    v = 1
    while m:
        if m & 1:
            v = product(v, z)
        m >>= 1
        z = product(z, z)
    return v


def inv(z, f):
    a, b = 1, 0
    m = f
    while z:
        if z.bit_length() < m.bit_length():
            z, m, a, b = m, z, b, a
        d = z.bit_length() - m.bit_length()
        z ^= m << d
        a ^= b << d
    assert m == 1
    return rem(b, f)


def as_T(z):
    # Evaluate with X^2=X+T, each step multiplying by X on both coefficients.
    a = b = 0
    for digit in bin(z)[2:]:
        a, b = ((b << 1) ^ int(digit)), a ^ b
    assert not b
    return a


def trace(r, g):
    size = g.bit_length() - 1
    val = 0
    for j in range(size):
        val ^= (r >> j) & 1
        r = rem(r << 1, g)
    return val


def trace_sign(m, ell):
    # specialize all rows to zero, hence R=g/h and F=0 at closing row.
    a, b = 2, 1
    for i in range(ell):
        a, b = poly_power(a ^ b, m), poly_power(a ^ b, m) ^ poly_power(a, m)
        if i == 0:
            num = as_T(a ^ (b << 1))
            den = as_T(b)
    psi = as_T(a ^ (b << 2))
    N = (m**ell + 1) // 2
    assert psi.bit_length() == N + 1
    r = rem(product(num, inv(den, psi)), psi)
    assert rem(product(den, r), psi) == num
    S = trace(r, psi)
    u = m // 2
    d = (N * (1 + u) + ell * u + comb(u, 2)) % 2
    assert S == d, (m, ell, d, S)
    return S


def rank_checks():
    from fractions import Fraction
    from math import factorial

    for m, b2, b3, cutoff in [(7, 96768, 129692416, 56), (11, 508464, 1465079616, 63)]:
        assert betti([m, m + 1, 3, 3], 2) == b2
        assert betti([m, m + 1, m, m + 1, 7, 7], 2) == b3
        C = Fraction(b2 - 1, 4) + Fraction(b3 - 1, 12)
        assert 2 ** (cutoff - 1) <= (300 * C / 17) ** 2 < 2**cutoff
    assert Fraction(39, 100) - Fraction(1, 3) == Fraction(17, 300)
    assert 345**2 < 2**17
    assert (Fraction(5, 12) - Fraction(39, 100)) * 12 * 345**2 > 110 * 345 + 1
    for m in range(3, 48, 2):
        for ell in range(2, 9):
            if m**ell > 24000:
                break
            trace_sign(m, ell)
            for j in range(2, 5):
                betti(
                    [m] * ((ell - 1) * (j - 1)) + [m + 1] * (j - 1) + [1 + j * (j - 1)] * ell, ell
                )
    assert sum(Fraction((-1)**i, factorial(i)) for i in range(6)) == Fraction(11, 30)
    assert Fraction(19, 60) < Fraction(77, 240)
    assert trace_sign(3, 2) == 0
    assert sum(
        Fraction((1 if j < 5 else 2) * (-1) ** (j + 1), 2 * factorial(j)) for j in range(1, 6)
    ) == Fraction(77, 240)
    print(
        "Verified both rank cutoffs, the coefficient 77/240 and specialization checks of the shift sign."
    )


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
    rank_checks()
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
