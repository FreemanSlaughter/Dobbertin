#!/usr/bin/env python3
"""Exact checks for general.tex. Run with assertions enabled (no -O)."""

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
    return [(i*a, j*b) for a in range(3, 14, 2) for b in range(3, 14, 2)
            for i, j in ((1, -1), (-1, 1), (-1, -1))]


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
    assert table[-3, 3] == (42, (5, 7), 18)
    assert len(table) == 108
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
    assert next(rows, None) is None and (negative, positive) == (2583, 231)
    assert counts == {3: 46, 5: 82, 7: 68, 9: 19, 11: 11, 13: 3, 17: 1, 19: 1}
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
    # Logarithmic derivatives with u=w^R, v and h squares.
    assert u*k.differential()/k == (one+h*v)/((one+h*v/u)*(one+u))
    assert u*large.differential()/large == u*(v+one)/((u+v)*(one+u))


def check_character_orders():
    """Compute the raw Laurent orders before simplification of the formulas."""
    examples = [
        (-15,-11), (-17,-27), (-609,-87), (-49,-35), (-3,-5),
        (-49,35), (-3,5), (-5,5), (-15,11), (-17,15), (-17,27),
        (-65,55), (-119,85), (-7,3), (-7,5), (-3,7), (-3,11)]
    for a, b in examples:
        t = (1-a)//2
        m = abs(b)
        g = gcd(t, m)
        R, P = m//g, t//g
        eta = 1 if b > 0 else -1
        Q = P & -P
        delta = eta*(m*R+a*P)
        c = V if g > 1 else one
        u, v = U**R, c*U**(2*eta*P)
        h = u**(2*b)*v**(a-1)
        assert h*v == c**a*U**(2*delta)
        _, small, large = characters(u, v, h)
        k = small if Q == 1 else large
        if eta < 0:
            if delta < 0 and P == Q and low(delta) == -delta:
                assert k.order() == -2*(R+1)
            if delta > 0 and g == 1 and R*low(delta) == delta:
                assert k.order() == R
            if delta == 0:
                assert k.order() == -2*R
        elif delta >= 0:
            if Q == 1:
                assert k.order() == R+3*min(0, 2*delta-R)-2*min(0, delta-P)
            else:
                assert k.order() == (4*P+3*min(0, R-2*P)
                                     +2*min(0, delta-R)-2*min(0, delta-P))


def check_degree_ten():
    s, alpha = U, V
    p = s**2+alpha/s
    b = ((s*s+s)**3+(s*s+s)*p*(p+s+one))/(p**3*s**3)
    quintic = s**5+alpha*s**2+alpha*s+alpha**2
    numerator = (s+one)*quintic
    denominator = s*(s**3+alpha)**3
    assert b == numerator/denominator
    assert quintic.differential() == s**4+alpha
    assert numerator.order() == 0
    assert max(i for i, _, _ in numerator.top) == 6
    assert max(i for i, _, _ in denominator.top) == 10
    assert (numerator.differential()*s*(s**3+alpha)+numerator*alpha ==
            (s**4+alpha)*(s**4+alpha**2))
    # Substitution of alpha=s^3, then alpha=s^4.
    assert s**5+s**3*s**2+s**3*s+s**6 == s**4*(one+s**2)
    assert s**5+s**4*s**2+s**4*s+s**8 == s**6*(one+s**2)
    # Local parameter h=1/s at infinity.
    b_inf = ((one+s)*(one+alpha*s**3+alpha*s**4+alpha**2*s**5) /
             (one+alpha*s**3)**3)
    assert (b_inf+one+s).order() >= 2


def low(n):
    assert n
    return n & -n


def check_boundary(r, m):
    d = gcd(r, m)
    # Positive r, negative m. Odd-index obstructions to a matching.
    t = (r-1)//2
    g = gcd(t, m)
    if r < 2*m:
        N = 2*m*m+max(0, 2*m*m-r*r)+max(0, 2*t*t-m*m)
        if not N % 2:
            assert 2*t*t < m*m and r*r > 2*m*m
            index = min(r, r*r-2*m*m)//d
            assert index > 1 and index % 2
        if 2*t*t > m*m:
            H0 = (2*t*t-m*m)//g
            assert H0 % 2 and m*m != g*H0
    else:
        N = 2*m*m+(t-m)+(r*t-m*m-m)
        assert N > 0 and N % 2
        M, S = m//d, r//d
        j = S-2*M
        assert j % 2 and j > 0 and gcd(M, j) == 1
        assert (r*r-2*m*m)//d > S
        if r == 2*m+1:
            k = low(m+1)
            if k < m+1:
                assert 2*k < m
            else:
                h = k.bit_length()-1
                assert h >= 2
                assert (r-2*m, r-m) == (1, 1 << h)
                for n in range(3, 6*h+8, 2):
                    M0 = (1 << n)-1
                    e = (n+1)//2
                    sigma = 1 << e
                    assert (r-m*sigma)*(1+sigma) % M0 == (1+(k*sigma)) % M0
                    choices = [2*h+1, 2*h-2, 2*h+4, 6*h+2, 6*h+4]
                    assert any(not (z % n) for z in choices) == any(
                        not (v % n) for v in (e+h, e+h-3*e, e+h+3*e,
                                             e-3*(e+h), e+3*(e+h)))
        elif m == g and t//g == low(t):
            assert j > m and d == 1
    # Negative r, positive m.
    t = (r+1)//2
    g = gcd(t, m)
    if r*r > 2*m*m:
        assert (r*r-2*m*m)//d != r
    if m <= r:
        if m*m > 2*t*t:
            assert (m*m-2*t*t)//g != r
    else:
        j = gcd(r, m-1)
        assert (m*(m-1)-r*t)//j > r
        if m-t == r:
            assert d == 1 and 2*m*m-r*r > r
    # Two negative coefficients.
    N = max(r*r, 2*m*m)+abs(r*r-2*m*m)
    if N % 2 == 0:
        assert r*r > 2*m*m and (r*r//d) % 2


def check_negative(r, m, g, P, R, Q, p):
    delta = r*P-m*R
    if not delta:
        assert g == P == p and g > 1 and R*R == 2*P*P-1
        assert P < R < 2*P
        return
    s = low(delta)
    if delta == R*s and g == 1:
        assert r % R == 0 and r//R >= 3
        assert P > R and Q == 1 and delta > P+R
    if delta == -p*s:
        # A primitive c needs c^(mR/p)=1. Check that requirement explicitly.
        if (m*R) % p == 0 and (m*R//p) % m == 0:
            assert p == 1 and R > 1
            if Q == 1:
                assert s >= 2
                order = R+3*(-2*s-R)-2*(1-s)+4*s
            else:
                assert s == 1
                order = 2*(delta-R)
            assert order == -2*(R+1) and gcd(order, R) == 1


def check_mixed(r, m, g, P, R, Q, p):
    delta = m*R-r*P
    if delta < 0:
        if p == R:
            assert p == R == 1 and g == m
        else:
            assert gcd(min(p, R), abs(p-R)) == 1
            s = low(delta)
            for epsilon in (0, 1):
                assert R*(r*Q-m+s) != (R-p)*(r*Q+epsilon*s)
                assert -p*(r*Q-m+s) != (R-p)*(-m+epsilon*s)
        return
    if delta == 0:
        assert R > P and 2*(R-P) > 2 and gcd(2*P, 2*(R-P)) == 2
        return
    assert R > P and R >= 3
    if delta == R and g == 1:
        assert r == m == 3 and P == Q == 2
        return
    if Q == 1:
        o = R+3*min(0, 2*delta-R)-2*min(0, delta-P)
        if delta < P:
            assert gcd(2*P, o, 2*delta) <= 2
        else:
            assert 2*delta > R and o == R and gcd(2*P, o) == 1
        k = low(R-P)
        if P == 1 and R == 3:
            assert g > 1 and delta == 7*g+1
            if g%3 == 0 and (4*g-3)%(3*g) == 0:
                assert g == 3
            return
        # Compare all possible valuations at a competing finite point.
        for value in (1, k, k+1):
            if value % P:
                continue
            f = value//P
            if value == 1:
                assert P == 1 and f*o > 3
            else:
                assert f*o not in (2*k, 2*k+3, 2*k-2)
        return
    o = 4*P+3*min(0, R-2*P)+2*min(0, delta-R)-2*min(0, delta-P)
    E = min(R, delta)
    assert gcd(2*p, 2*E, o) <= 2
    if delta == R:
        assert g > 1
        return
    k = low(delta-R)
    for mult in (1, k, k+1):
        if mult % E:
            continue
        f = mult//E
        if mult == 1:
            assert o > 3
            continue
        if f*o in (2*k-2, 2*k, 2*k+3):
            assert R == 2*P+1 and f == 1 and k == 2*P
            assert p == 1 and g > 1 and (2*P-1) % g


def main():
    check_finite(read_classifications())
    print("108 exact cutoffs and raw and shifted Wan-Zhang coefficient checks")
    check_local_formulas()
    check_character_orders()
    check_degree_ten()
    print("Symbolic ramification identities, Laurent orders, and degree-ten quotient checks")
    for r in range(3, 514, 2):
        for m in range(3, 514, 2):
            t = (r+1)//2
            g = gcd(t, m)
            P, R = t//g, m//g
            Q = low(P)
            check_boundary(r, m)
            check_negative(r, m, g, P, R, Q, P//Q)
            check_mixed(r, m, g, P, R, Q, P//Q)
    print("Boundary and character arithmetic for 65,536 absolute coefficient pairs")


if __name__ == "__main__":
    main()
