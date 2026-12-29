"""Independent checker for the degree reduction, its constants and data."""

import csv
import sys
from fractions import Fraction
from functools import cache
from itertools import combinations
from math import comb, gcd
from pathlib import Path

sys.dont_write_bytecode = True
import moments

if not __debug__:
    raise SystemExit("Run Python without -O")


def compression():
    # WZ: binomial series, multiplication by one factor at a time,
    # and summation of the individual alternating cohomology bounds.
    x = Fraction(7, 200)
    a, b = Fraction(164317, 10000), Fraction(42056, 10000)
    c, d = 9 / (x * (1 - 2 * x)**2), 4 / (1 - x)**2
    assert c**(2 * a.denominator) < 2**a.numerator
    assert d**(2 * b.denominator) < 2**b.numerator
    for ell in range(1, 33):
        for s in [3, 4, 7, 18, 80, 256]:
            h = [sum((2**j * comb(2 * ell - 1 + j, j)
                      * comb(2 * s - 1 + i - j, i - j))
                     for j in range(i + 1)) for i in range(ell + 1)]
            alt = [1] + [0] * ell
            for degree in [2] * (2 * s) + [3] * (2 * ell):
                for i in range(1, ell + 1):
                    alt[i] += (degree - 1) * alt[i - 1]
            assert h == alt
            prod = 4**s * 9**ell
            bound = prod * sum(h[ell % 2::2]) + ell % 2
            assert bound == sum(
                prod * sum((-1)**(j-i) * h[i] for i in range(j+1))
                - (j > 0) * (-1)**j for j in range(ell + 1))
            assert bound - 1 <= c**ell * d**s
    # Unit ball by orthants with i negative coordinates. In each orthant
    # the two maxima have sum <=1. The volume is the beta integral 1/C(3,i).
    volume = sum(Fraction(comb(3, i), comb(3, i)) for i in range(4))
    assert volume == 4
    cutoff = 8 * a * b**3
    assert 9778 < cutoff < 9779
    for n in (9778, 9779):
        body = (2 * volume * n**4) / (4 * a * b**3)
        assert (body > 16 * n**3) == (n >= 9779)
    print("Betti expansions, exponential majorant and volume checked.")


def remainder(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def poly_gcd(x, y):
    while y:
        x, y = y, remainder(x, y)
    return x


def mul(x, y, f):
    out = 0
    while y:
        low = y & -y
        out ^= x << (low.bit_length() - 1)
        y ^= low
    return remainder(out, f)


def power(x, d, f):
    y = 1
    for i in reversed(range(d.bit_length())):
        y = mul(y, y, f)
        if d >> i & 1:
            y = mul(y, x, f)
    return y


@cache
def irreducible(n, tail):
    assert 2 <= n <= 55 and 0 < tail < 1 << n
    f = (1 << n) + tail
    t = 2
    for i in range(1, n + 1):
        t = mul(t, t, f)
        if i <= n // 2 and poly_gcd(t ^ 2, f) != 1:
            return False
    return t == 2


@cache
def field(n):
    return (1 << n) + next(t for t in range(1, 1 << n, 2) if irreducible(n, t))


@cache
def frobenius(f, i):
    n = f.bit_length() - 1
    if not i:
        return tuple(1 << k for k in range(n))
    return tuple(mul(x, x, f) for x in frobenius(f, i - 1))


def apply(cols, x):
    z = 0
    while x:
        y = x & -x
        z ^= cols[y.bit_length() - 1]
        x ^= y
    return z


def direct_moments(m):
    """Enumerate the conjugation-stable pairs in the quadratic extension."""
    q = 1 << m
    f = field(2 * m)
    conj = frobenius(f, m)
    # The trace of the quadratic extension is onto the small field.
    small = {0}
    for i, x in enumerate(conj):
        t = x ^ (1 << i)
        small |= {y ^ t for y in small}
    assert len(small) == q
    t = 2 ^ conj[1]
    delta = mul(2, power(t, q - 2, f), f)
    assert apply(conj, delta) == delta ^ 1
    pairs = [y ^ u for y in small if not y & 1 for u in (0, delta)]
    assert len(pairs) == q

    def test(d, bits):
        values = [power(x, d, f) ^ power(x ^ 1, d, f) for x in pairs]
        assert all(apply(conj, v) == v for v in values)
        for j, bit in enumerate(bits):
            k = q - 1 - (2 * j + 1)
            total = 0
            for v in values:
                total ^= power(v, k, f)
            assert total == bit, (m, d, k, total, bit)

    def at(states, skip):
        for _ in range(skip):
            next(states)
        return next(states)[1]

    for a, b, _, _ in moments.FIXED:
        test(a + q * b, at(moments.fixed_states(a, b), m - 6))
    if m % 2 and m >= 9:
        h = (m - 1) // 2
        for i, d in enumerate((6 + (1 << h) * (1 + q),
                               5 + q + (1 << (h + 1)) * q**(h % 2))):
            p, r = [at(moments.welch_states(i, c), h - 4) for c in (0, 1)]
            test(d, [u ^ v for u, v in zip(p, r)])
    print("Direct lift moments checked in degree", 2 * m)


def orbits(n):
    count = 0
    for a, b, c in combinations(range(1, n), 3):
        s = (0, a, b, c)
        d = sum(1 << i for i in s)
        if all(d <= sum(1 << ((i - j) % n) for i in s) for j in s):
            count += 1
            yield (a, b, c), d
    # Burnside: a rotation of order r fixes C(n/r,4/r) supports for r | 4.
    expected = comb(n, 4)
    if n % 2 == 0:
        expected += comb(n // 2, 2)
    if n % 4 == 0:
        expected += 2 * (n // 4)
    assert count * n == expected


def small_degrees():
    table = {}
    for n in range(4, 14):
        f = field(n)
        apn = []
        for _, d in orbits(n):
            seen = set()
            for x in range(0, 1 << n, 2):
                v = power(x, d, f) ^ power(x + 1, d, f)
                if v in seen:
                    break
                seen.add(v)
            else:
                apn.append(d)
        table[n] = sorted(apn)
    assert table == {4: [], 5: [15], 6: [], 7: [15, 23, 27, 29, 43],
                     8: [39], 9: [27], 10: [57], 11: [43, 57],
                     12: [], 13: [57, 71]}
    print("Direct APN orbits", table)
    return table


DIMENSIONS = tuple(range(14, 28)) + tuple(range(29, 54, 2))


def witnesses(filename):
    count = 0
    subfields = 0
    with filename.open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == "n,a,b,c,m,tail,x,y".split(",")
        for n in DIMENSIONS:
            for support, d in orbits(n):
                if d == 57 and n % 3:
                    continue
                nn, a, b, c, m, tail, x, y = map(int, next(rows))
                assert nn == n and support == (a, b, c)
                assert 2 <= m <= n and n % m == 0 and irreducible(m, tail)
                assert 0 <= x < 1 << m and 0 <= y < 1 << m and x ^ y > 1
                modulus = (1 << m) + tail
                maps = [frobenius(modulus, i % m) for i in support]

                def image(z):
                    v = z
                    for linear in maps:
                        v = mul(v, apply(linear, z), modulus)
                    return v
                assert image(x) ^ image(x ^ 1) == image(y) ^ image(y ^ 1)
                count += 1
                subfields += int(m != n)
        assert next(rows, None) is None
    assert count == 39867
    print("Verified", count, "collisions including", subfields, "in proper subfields.")


if __name__ == "__main__":
    assert gcd(43, 75) == gcd(28, 45) == gcd(3+2**75+2**45, 2**225-1) == 1
    moments.check()
    compression()
    for degree in (6, 9, 11):
        direct_moments(degree)
    small_degrees()
    witnesses(Path(__file__).with_name("witnesses.csv"))
