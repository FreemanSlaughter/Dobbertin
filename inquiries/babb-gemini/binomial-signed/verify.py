#!/usr/bin/env python3
"""Exact checks for signed.tex. Run with assertions enabled (no -O)."""

import csv
from array import array
from collections import Counter
from functools import cache
from math import comb, gcd, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Verification requires assertions. Run without -O.")

HERE = Path(__file__).resolve().parent

def rows(m):
    """Six rows of the signed theorem, with the Kasami exception omitted."""
    assert m >= 3 and m & 1
    return [(1, -m), (-m, 1)] + ([(m, -1)] if m > 3 else []) + [
        (-1, m), (-1, -m), (-m, -1)]


def grid():
    return [(1, -1)] + [pair for m in range(3, 22, 2) for pair in rows(m)]


def betti(a, b):
    """Compute each original M term and compare with the shifted formula."""
    d1 = abs(a)+abs(b)-1+2*max(0, -a)+2*max(0, -b)
    d2 = abs(a)+2*abs(b)-1+2*max(0, -a)+4*max(0, -b)
    degrees = [d1, d2, 13]
    n = len(degrees)
    coeff = [1, 0, 0]
    for d in degrees:
        for k in (1, 2):
            coeff[k] += d*coeff[k-1]
    total = sum(
        prod(degrees)*sum((-1)**i * comb(n+k, i) * coeff[k-i]
                          for i in range(k+1)) - (0 if k == 0 else (-1)**k)
        for k in range(3))
    h2 = sum((u-1)*(v-1) for i, u in enumerate(degrees) for v in degrees[i:])
    assert total == prod(degrees)*(1+h2)
    return total



def read_classifications():
    table = {}
    with (HERE / "classifications.csv").open(encoding="ascii", newline="") as stream:
        records = csv.reader(stream)
        assert next(records) == ["a", "b", "B", "N0", "witnesses", "apn"]
        for a, b in grid():
            aa, bb, bound, n0, count, apn = next(records)
            assert (a, b) == (int(aa), int(bb))
            bound, n0, count = int(bound), int(n0), int(count)
            assert bound == betti(a, b)
            assert (1 << (n0-1)) <= (bound-1)**2 < (1 << n0)
            good = tuple(map(int, apn.split()))
            assert good == tuple(sorted(set(good)))
            assert all(n in range(3, n0, 2) for n in good)
            table[a, b] = n0, good, count
        assert next(records, None) is None
    assert table[1, -1] == (32, (5,), 14)
    assert len(table) == 60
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
        assert next(records) == ["a", "b", "n", "tail", "x", "y"]
        rows = iter([tuple(map(int, row)) for row in records])
    negative = positive = 0
    counts = Counter()
    for (a, b), (n0, good, count) in table.items():
        used = 0
        for n in range(3, n0, 2):
            exponent = (a + (b << ((n+1)//2)) - 1) % ((1 << n)-1) + 1
            if n in good:
                check_apn(n, exponent)
                counts[n] += 1
                positive += 1
                continue
            aa, bb, nn, tail, x, y = next(rows)
            assert (a, b, n) == (aa, bb, nn)
            f = field(n, tail)
            assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
            assert derivative(x, exponent, f) == derivative(y, exponent, f)
            used += 1
        assert used == count
        negative += used
    assert next(rows, None) is None and (negative, positive) == (1315, 138)
    assert counts == {3: 26, 5: 49, 7: 38, 9: 16, 11: 5, 13: 1, 15: 2, 17: 1}
    print(f"{negative} direct collision checks, {positive} exhaustive APN checks")


# Small exact Laurent calculus over F_2 in three independent variables.
# A polynomial is the set of exponent triples that have odd coefficient.
UNIT = frozenset({(0, 0, 0)})
ZERO = frozenset()


def times(left, right):
    if left == UNIT:
        return right
    if right == UNIT:
        return left
    if left == right:
        return frozenset((2*x, 2*y, 2*z) for x, y, z in left)
    value = set()
    for x, y, z in left:
        for u, v, w in right:
            key = x+u, y+v, z+w
            if key in value:
                value.remove(key)
            else:
                value.add(key)
    return frozenset(value)


class Rational:
    def __init__(self, top, bottom=UNIT):
        assert bottom
        if not top:
            bottom = UNIT
        if top == bottom:
            top = bottom = UNIT
        self.top, self.bottom = top, bottom

    def __add__(self, rhs):
        if self.bottom == rhs.bottom:
            return Rational(self.top ^ rhs.top, self.bottom)
        return Rational(times(self.top, rhs.bottom) ^ times(rhs.top, self.bottom),
                        times(self.bottom, rhs.bottom))

    def __mul__(self, rhs):
        return Rational(times(self.top, rhs.top), times(self.bottom, rhs.bottom))

    def __truediv__(self, rhs):
        return Rational(times(self.top, rhs.bottom), times(self.bottom, rhs.top))

    def __pow__(self, n):
        if n < 0:
            return Rational(self.bottom, self.top)**(-n)
        if n == 0:
            return Rational(UNIT)
        if n == 1:
            return self
        x = (self*self)**(n//2)
        return x*self if n % 2 else x

    def __eq__(self, rhs):
        return times(self.top, rhs.bottom) == times(self.bottom, rhs.top)

    def order(self):
        if not self.top:
            return float("inf")
        return min(x for x, _, _ in self.top) - min(x for x, _, _ in self.bottom)

    def differential(self):
        def diff(f):
            return frozenset((x-1, y, z) for x, y, z in f if x & 1)
        return Rational(times(diff(self.top), self.bottom) ^ times(self.top, diff(self.bottom)),
                        times(self.bottom, self.bottom))


one, zero = Rational(UNIT), Rational(ZERO)
U, V, H = [Rational(frozenset([e])) for e in ((1,0,0), (0,1,0), (0,0,1))]


def coefficients(u, v, alpha, beta, epsilon, first):
    """Solve the level of A to order three in scaled increments.

    alpha=u^a v^b, beta=u^(2b) v^a.  The normalized local equations
    have coefficients [i,j] equal to the corresponding binomial factors
    times 1+alpha/(u^i v^j), respectively 1+beta/(u^i v^j).
    epsilon is binomial(a,2)=binomial(a,3) modulo two.
    """
    def f(i, j):
        return one+alpha/(u**i*v**j)

    def g(i, j):
        return one+beta/(u**i*v**j)

    if first:
        assert f(1, 0) == zero
        z2 = epsilon*f(2, 0)/f(0, 1)
        z3 = (epsilon*f(3, 0)+z2*f(1, 1))/f(0, 1)
        return g(2, 0)+g(0, 1)*z2, g(0, 1)*z3
    assert g(0, 1) == zero
    x1 = f(0, 1)/f(1, 0)
    return (epsilon*g(0, 2)+g(2, 0)*x1**2,
            epsilon*g(0, 3)+g(2, 1)*x1**2)


def characters(u, v, h):
    # On the first critical curve, h=u^(2b) v^(a-1).
    j = (u*(u+v)*(v+u**2)*(one+h*v/u)**3 /
         ((one+u)**2*v**2*(one+h)**2*(one+h*v)))
    k = (u*(v+u**2)*(one+h*v/u)**3 /
         (v*(one+u)*(one+h)*(one+h*v)**2))
    large = ((one+u/v)**3*(one+h*v/u**2) /
             ((one+u)*(one+one/v)**2*(one+h)))
    return j, k, large


def check_local_formulas():
    u, v, h = U, V, H
    j, k, large = characters(u, v, h)
    # First critical curve, treating h=u^(2b) v^(a-1) as free.
    b2, b3 = coefficients(u, v, u, h*v, one, True)
    assert b2 == (u**2+v)*(one+h*v/u)/(u*(u+v))
    assert b2**3/(b3**2*(one+h*v)) == j
    b2, b3 = coefficients(u, v, u, h*v, zero, True)
    assert b2 == one+h*v/u**2 and b3 == zero
    # Second curve in its own coordinates, h=u^(a-1) v^b.
    b2, b3 = coefficients(u, v, h*u, v, one, False)
    assert b2 == (u+v)**2*(one+h**2*u**2/v)/(u**2*v*(one+h)**2)
    assert b3 == ((u+v)*(one+h*u)/(u*v*(one+h)))**2
    # Pull back the second curve by (u,v) -> (v,u^2).
    for epsilon, claimed in ((one, k), (zero, large)):
        b2, b3 = coefficients(v, u**2, h*v, u**2, epsilon, False)
        assert b2**3/(b3**2*(one+u**2)) == claimed**2



def check_signed_orders():
    # The free parameter w and the two ratio coordinates use Laurent monomials.
    # This checks both K_1 formulas symbolically via check_local_formulas,
    # then substitutes the signed exponents of the six families.
    for m in range(3, 258, 2):
        for a, b in rows(m)[1:]:
            u, v = U**b, U**(1-a)
            h = u**(2*b)*v**(a-1)
            _, k, large = characters(u, v, h)
            epsilon = a % 4 == 3
            if not epsilon:
                k = large
            if (a, b) == (-m, 1):
                assert (k+(one if epsilon else zero)).order() == 1
            elif (a, b) == (m, -1):
                assert k.order() == 4-m
            elif (a, b) == (-1, m):
                assert k.order() == m
            elif (a, b) == (-1, -m):
                assert k.order() == -2*m-2
                assert (k*U**(2*m+2)+one+U**m).order() > m
            else:
                assert (a, b) == (-m, -1)
                assert (k+(zero if epsilon else one)).order() == 1


def check_poles():
    # Verify the arithmetic obstruction to a block system for every row.
    for m in range(3, 10002, 2):
        data = [
            (2*m*m-1, (2*m,), 4*m*m-1),
            (m*m-2, (m,), 2*m*m-2),
            (m*(m-1)-1, (1,m-1), m*m-1),
            (2*m*m, (2*m*m-1,), 4*m*m-1),
            (m*m, (m*m-2,), 2*m*m-2),
        ]
        data[0] = (2*m*m-1, (2*m,), 4*m*m-1)
        if m >= 5:
            H = m*(m-1)//2-2
            data.append((H, (2,(m-3)//2), (m*m-3)//2))
            E = 2*H
            e = (m-1) & -(m-1)
            assert 2*(E+e-2) < 3*E-2
        for i, (h, others, n) in enumerate(data):
            assert gcd(h, n) == 1
            assert h + sum(others)*(m if i < 2 else 1) == n
            min_outer = 3 if n % 2 else 2
            for other in others:
                assert (h+other)*min_outer > n*gcd(h, other)
        assert m*(m+1) < 2*m*m-2


def main():
    check_finite(read_classifications())
    print("60 exact threshold and Wan-Zhang coefficient checks")
    check_local_formulas()
    check_signed_orders()
    print("Symbolic local coefficients and signed Laurent orders through m=257")
    check_poles()
    print("Pole-degree and different inequalities through m=10001")


if __name__ == "__main__":
    main()
