#!/usr/bin/env python3
"""Exact checks for valuations.tex. Run with assertions enabled (no -O)."""

import csv
from array import array
from collections import Counter
from functools import cache
from math import comb, gcd, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Verification requires assertions. Run without -O.")

HERE = Path(__file__).resolve().parent


def grid():
    persistent = {(1, 2), (1, 4), (1, 8), (9, -2)}
    return [(i*a, j*c) for a in range(1, 14, 2) for c in range(2, 15, 2)
            for i in [1, -1] for j in [1, -1]
            if (i*a, j*c) not in persistent]


def betti(a, c):
    """Compute each original M term and compare with the shifted formula."""
    d1 = abs(a)+abs(c)-1+2*max(0, -a)+2*max(0, -c)
    d2 = abs(a)+2*abs(c)-1+2*max(0, -a)+4*max(0, -c)
    degrees = [d1, d2, 13]
    n = len(degrees)
    coeff = [1, 0, 0]
    for d in degrees:
        for k in (1, 2):
            coeff[k] += d*coeff[k-1]
    raw = [
        prod(degrees)*sum((-1)**i * comb(n+k, i) * coeff[k-i]
                          for i in range(k+1)) - (0 if k == 0 else (-1)**k)
        for k in range(3)]
    h1 = sum(d-1 for d in degrees)
    h2 = sum((u-1)*(v-1) for i, u in enumerate(degrees) for v in degrees[i:])
    P = prod(degrees)
    assert raw == [P, P*(h1-1)+1, P*(h2-h1+1)-1]
    assert sum(raw) == P*(1+h2)
    return sum(raw)


def read_classifications():
    table = {}
    with (HERE / "classifications.csv").open(encoding="ascii", newline="") as stream:
        records = csv.reader(stream)
        assert next(records) == ["a", "c", "B", "N0", "witnesses", "apn"]
        for a, c in grid():
            aa, bb, bound, n0, count, apn = next(records)
            assert (a, c) == (int(aa), int(bb))
            bound, n0, count = int(bound), int(n0), int(count)
            assert bound == betti(a, c)
            assert (1 << (n0-1)) <= (bound-1)**2 < (1 << n0)
            good = tuple(map(int, apn.split()))
            assert good == tuple(sorted(set(good)))
            assert all(n in range(3, n0, 2) for n in good)
            table[a, c] = n0, good, count
        assert next(records, None) is None
    assert len(table) == 192
    return table


def poly_rem(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def poly_gcd(x, y):
    while y:
        x, y = y, poly_rem(x, y)
    return x


def mul(x, y, f):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        y >>= 1
    return poly_rem(z, f)


@cache
def field(n, tail):
    assert n >= 3 and n & 1 and 0 < tail < (1 << n) and tail & 1
    f = (1 << n) | tail
    z = 2
    for j in range(1, n+1):
        z = mul(z, z, f)
        if j <= n//2:
            assert poly_gcd(f, z ^ 2) == 1
    assert z == 2
    return f


def power(x, exponent, f):
    y = 1
    for bit in bin(exponent)[2:]:
        y = mul(y, y, f)
        if bit == "1":
            y = mul(y, x, f)
    return y


def derivative(x, exponent, f):
    return power(x, exponent, f) ^ power(x ^ 1, exponent, f)


@cache
def cyclic_field(n):
    """Enumerate a full multiplicative cycle in one irreducible field basis."""
    tails = {3: 3, 5: 5, 7: 3, 9: 3, 11: 5, 13: 27, 15: 3, 17: 9, 19: 39}
    f = field(n, tails[n])
    for generator in range(2, 1 << n):
        xs = array("I", [1])
        y = generator
        while y != 1:
            xs.append(y)
            y = mul(y, generator, f)
        if len(xs) == (1 << n)-1:
            return xs
    raise AssertionError("Missing multiplicative generator")


def check_apn(n, exponent):
    q = 1 << n
    cycle = cyclic_field(n)
    values = array("I", [0])*q
    for i, x in enumerate(cycle):
        values[x] = cycle[(exponent*i) % (q-1)]
    seen = bytearray(q)
    for x in range(0, q, 2):
        image = values[x] ^ values[x+1]
        assert not seen[image]
        seen[image] = 1
    assert sum(seen) == q//2


def check_finite(table):
    with (HERE / "witnesses.csv").open(encoding="ascii", newline="") as stream:
        records = csv.reader(stream)
        assert next(records) == ["a", "c", "n", "tail", "x", "y"]
        rows = iter([tuple(map(int, row)) for row in records])
    negative = positive = 0
    counts = Counter()
    for (a, c), (n0, good, count) in table.items():
        used = 0
        for n in range(3, n0, 2):
            exponent = (a + (c << ((n+1)//2)) - 1) % ((1 << n)-1) + 1
            if n in good:
                check_apn(n, exponent)
                counts[n] += 1
                positive += 1
                continue
            aa, bb, nn, tail, x, y = next(rows)
            assert (a, c, n) == (aa, bb, nn)
            f = field(n, tail)
            assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
            assert derivative(x, exponent, f) == derivative(y, exponent, f)
            used += 1
        assert used == count
        negative += used
    assert next(rows, None) is None and (negative, positive) == (4284, 420)
    assert counts == {3: 82, 5: 155, 7: 116, 9: 44, 11: 19, 13: 4}
    print(f"{negative} direct collision checks, {positive} exhaustive APN checks")


def check_reduction():
    """Exercise each orientation of the output-Frobenius reduction."""
    for n in range(3, 40, 2):
        modulus, T = (1 << n)-1, 1 << ((n+1)//2)
        for x in range(-32, 33):
            for y in range(-32, 33):
                if not x or not y:
                    continue
                A, C = x, y
                while (A | C) % 2 == 0:
                    A //= 2
                    C //= 2
                rotation = x//A
                if A % 2 == 0:
                    A, C = C, A//2
                    rotation *= T
                k = (C & -C).bit_length()-1
                b = C >> k
                assert A % 2 and b % 2 and k >= 0
                assert (x+y*T - rotation*(A+(b << k)*T)) % modulus == 0
        for k in range(20):
            s = 2*k+1
            i = (n+s)//2
            assert gcd(i, n) == gcd(s, n)
            assert ((1+(1 << s)-(T << k))*(1+(1 << i))
                    - 1 - (1 << (3*i))) % modulus == 0
            for u in (2*s, 3*s, 4*s):
                g, remainder = divmod((1 << u)-1, (1 << s)-1)
                assert not remainder
                d = 1+(g << s)-(g << i)
                assert (d*(1+(1 << i))-1-(1 << (i+u))) % modulus == 0
                j = i+u
                tests = [i, j, j-3*i, j+3*i, i-3*j, i+3*j]
                multiples = [s, s+2*u, 2*u-2*s, 2*u+4*s, 2*s+6*u, 4*s+6*u]
                assert [v % n == 0 for v in tests] == [v % n == 0 for v in multiples]


def check_cardinalities():
    """Test the integer alternatives following the projective group argument."""
    for s in range(3, 32, 2):
        h = 1 << s
        for j in range(2, s):
            J, H = 1 << j, 1 << (s-j)
            assert J*H == h and J != H
            if J < H:
                V = H*(J+1)-J*J
                assert ((V & (V-1)) == 0) == (H == J*J)
            else:
                assert (H+1) % (J//H-1) or J//H == 2
                assert (H+1)*(J//H-1) < h+1
            for exponent in range(1, 41):
                M = 1 << exponent
                if J < H:
                    assert abs((M*J+1)**2-(H//J)*(J+1)**2) > (M-1)*(J+1)
                else:
                    assert abs((J//H)*(M*H+1)**2-(J+1)**2) > (M-1)*(H+1)
        # Exact squared endpoints for the two-digit intervals in Section 12.
        for d in range(2, 41):
            L = (1 << d)+1
            M = 1 << ((s-1)//2+d)
            lower, upper = (6*M, 8*M) if d <= 4 else (5*M, 6*M)
            assert lower*lower < 16*h*L*L
            assert 16*(h*L+2)**2 < upper*upper*h


def check_chart():
    """Check the algebra of the double-infinity chart at finite points."""
    f = field(11, 5)
    mask = (1 << 11)-1

    def p(x, d):
        assert x
        return power(x, d % mask, f)

    def divide(a, b):
        return mul(a, p(b, -1), f)

    for j in (3, 5, 7, 9):
        J = 1 << j
        h = J**3
        assert gcd(j, 11) == 1 and h-J**2 > 0
        for x in range(2, 64):
            z = x+93
            delta = J*J-J+1
            B_root = divide(1 ^ p(x, delta), p(x ^ 1, delta))
            K = divide(mul(x, p(1 ^ p(x, J-1), J+1), f), p(x ^ 1, J*J+1))
            assert B_root ^ K == 1

            def F(t):
                value = divide(p(mul(t, t ^ 1, f), J), p(t, J) ^ t)
                assert value == (p(t, J) ^ t ^ 1 ^
                                 divide(mul(t, t ^ 1, f), p(t, J) ^ t))
                return value

            def A(x, z):
                return (mul(p(x, 1-J), z, f) ^
                        mul(p(x ^ 1, 1-J), z ^ 1, f))

            X, Z = p(x, -1), p(z, -1)
            P, Q = divide(Z, p(X, J)), divide(p(X, h), p(Z, J))
            assert p(X, h-J**2) == mul(p(P, J), Q, f)
            assert divide(p(Z, h), p(p(X, h), J)) == p(P, h)
            for t, y, ratio in ((x, z, P), (z, p(x, h), Q)):
                assert mul(F(t), A(t, y) ^ 1, f) == (p(t, J) ^ y)
                R = divide(F(t), p(t, J))
                assert mul(mul(ratio, R, f), A(t, y) ^ 1, f) == (ratio ^ 1)


def main():
    check_reduction()
    check_cardinalities()
    check_chart()
    print("Reduction, cardinality arithmetic, interval, and double-infinity checks")
    check_finite(read_classifications())
    print("192 exact cutoffs and raw and shifted Wan-Zhang coefficient checks")


if __name__ == "__main__":
    main()
