#!/usr/bin/env python3
"""Exact checks for positive.tex. Run with assertions enabled (no -O)."""

import csv
from array import array
from collections import Counter
from functools import cache
from math import comb, gcd, prod
from pathlib import Path

if not __debug__:
    raise RuntimeError("Verification requires assertions. Run without -O.")

HERE = Path(__file__).resolve().parent
# B_2, N_0, first rank dimension (when used), APN dimensions, certificate count.
TABLE = {
    (3, 3): (30800, 30, None, (5, 7), 12),
    (3, 5): (129360, 34, 55, (5, 7), 14),
    (5, 3): (86800, 33, None, (3, 5, 7), 12),
    (5, 5): (275940, 37, 58, (5, 7), 15),
    (7, 3): (197640, 36, None, (3, 9), 15),
    (11, 7): (2705040, 43, 68, (5, 7), 18),
    (21, 15): (48755000, 52, 81, (5,), 24),
    (51, 35): (1634142000, 62, 96, (5,), 29),
}


def betti(a, b, j):
    """Compute the three original M terms and the shifted-series formula."""
    degrees = [a+b-1, a+2*b-1]*(j-1) + [1+2*j*(j-1)]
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


def exceptional(a, b):
    t, g = (a-1)//2, gcd((a-1)//2, b)
    P, R = t//g, b//g
    Q = P & -P
    p = P//Q
    delta = a*P-b*R
    assert delta
    s = delta & -delta
    if delta == p*s:
        assert not g % p
        return g//p
    if delta == -R*s:
        assert not a % R
        return 1
    return 0


def grid():
    return [(a, b) for a in range(3, 32, 2) for b in range(3, 32, 2)] + [(51, 35)]


def read_classifications():
    table = {}
    with (HERE / "classifications.csv").open(encoding="ascii", newline="") as stream:
        records = csv.reader(stream)
        assert next(records) == ["a", "b", "B2", "N0", "NW", "witnesses", "apn"]
        for a, b in grid():
            aa, bb, bound, n0, nw, count, apn = next(records)
            assert (a, b) == (int(aa), int(bb))
            good = tuple(map(int, apn.split()))
            assert good == tuple(sorted(set(good)))
            assert all(n in range(3, int(n0), 2) for n in good)
            row = int(bound), int(n0), (int(nw) if nw else None), good, int(count)
            table[a, b] = row
            if (a, b) in TABLE:
                assert TABLE[a, b] == row
        assert next(records, None) is None
    return table


def check_bounds(table):
    for (a, b), (bound, n0, nw, _, _) in table.items():
        assert betti(a, b, 2) == bound
        assert (1 << (n0-1)) <= (bound-1)**2 < 1 << n0
        assert (nw is None) == (exceptional(a, b) == gcd((a-1)//2, b))
        if nw is not None:
            # (39/100 - 1/3) sqrt(q) > (B2-1)/4 + (B3-1)/12
            need = 25*(3*(bound-1) + betti(a, b, 3)-1)
            assert (17**2 << (nw-1)) <= need**2 < (17**2 << nw)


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
    for (a, b), (_, n0, _, good, count) in table.items():
        used = 0
        for n in range(3, n0, 2):
            exponent = a + (b << ((n+1)//2))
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
    assert next(rows, None) is None and (negative, positive) == (4916, 489)
    assert counts == {3: 96, 5: 184, 7: 136, 9: 46, 11: 17,
                      13: 7, 15: 1, 17: 1, 19: 1}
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


def check_expansions():
    r, d = U, V
    for m in (3, 7, 15, 31):
        # Case I.
        u, v = r**m, r**(1-m)
        j, k, _ = characters(u, v, u**(m+1)/v)
        for l in (j, k):
            assert (l/u+one).order() >= m
        A = (one+u)**(1-m)*(one+v)**(-m)
        assert (A/r**(m*(m-1))+one+r**(m-1)).order() >= m
        # Case II, with d an indeterminate and c=d^2.
        c = d**2
        u, v = r, c/r**2
        j, k, _ = characters(u, v, r**(-2*m))
        y = r/((one+r)*(one+r/d))
        assert (j*y**6/c**2+one+(y**2+y**3)/c).order() >= 4
        assert (k*y**4/c+one+y).order() >= 2
    # Case III. The normalized series has its first odd term at degree R.
    for Q in (2, 4, 8, 16):
        for R in (3, 5, 7, 9, 11):
            c = d**(2*Q)
            h = d**(2-2*Q)*r**(2*Q-2)
            _, _, k = characters(r**R, c/r**(2*Q), h)
            normalized = k*r**(2*R+2)/d**2
            assert (normalized+one).order() > 0
            assert (normalized.differential()+r**(R-1)).order() > R-1


def check_degrees(a, b):
    """Count canceled roots via cyclic exponents, independently of the formula."""
    t, d = (a-1)//2, gcd(a, b)
    g = gcd(t, b)
    P, R = t//g, b//g
    Q = P & -P
    p = P//Q
    delta = a*P-b*R
    s = delta & -delta
    N = (a*a+2*b*b-2*d+1)//2
    # All relevant roots of unity embed in a cyclic group of order b*p.
    order = b*p
    D = 0
    missing = 0
    for c in range(g):  # c represents the root with exponent c*p
        group1 = set(range(0, order, order//R))
        group2 = set(range((c*pow(Q, -1, b)) % b, order, b))
        assert all((P*z-c*p) % order == 0 for z in group2)
        degree = a*P+b*R
        j, remainder = divmod(min(a*P, b*R), p*R)
        is_power = remainder == 0
        for z in group1 | group2:
            denominator = b*(z in group1) + a*Q*(z in group2)
            numerator = s if (delta*z-a*c*p) % order == 0 else 0
            degree -= min(numerator, denominator)
            multiplicity = p*(z in group1) + R*(z in group2)
            is_power &= denominator-numerator == j*multiplicity
        assert degree >= 2*min(a*P, b*R)
        missing += is_power and degree == 2*min(a*P, b*R)
        D += degree
    hx, hz, h = min(a*Q, s), min(b, s), min(a*Q+b, s)
    assert D == a*t+b*b-(g-1)*hx-(d-1)*hz-h
    assert missing == exceptional(a, b)
    rho = -t+(g-1)*hx+(d-1)*(hz-1)+h-2
    # Riemann-Hurwitz with the entire different, including wild poles.
    assert 2*t*b+D+N+rho == 2*t*(b-1)-2+2*N
    assert 3*rho < N
    if missing == g:
        assert ((a == b and not (b & (b+1))) or
                (a == 2*b+1 and not (b & (b+1))) or
                (Q > 1 and P == Q and delta == 1))
    elif missing:
        if delta > 0:
            F = (g-missing)*(2*g*P*R+a*P+b*R)
            assert F > 2*t*b+2*missing*b
        else:
            F = (g-1)*(2*g*P*R+a*P+b*R-hx)
            assert F > 2*t*b+2*P*R


def main():
    table = read_classifications()
    check_bounds(table)
    check_finite(table)
    print("226 complete threshold and Wan-Zhang coefficient checks")
    check_local_formulas()
    check_expansions()
    print("Symbolic local coefficient identities and Laurent expansion checks")
    checked = 0
    for a in range(3, 130, 2):
        for b in range(3, 130, 2):
            check_degrees(a, b)
            checked += 1
    print(f"Cyclic cancellation and different cross-checks for {checked} coefficient pairs")


if __name__ == "__main__":
    main()
