"""Finite checks for the quadratic-denominator draft. Python 3.10+, no dependencies."""
from collections import defaultdict
from math import gcd
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "poles"))
from verify import allowed, checks  # pole conditions and secant field arithmetic


class Element:
    """Polynomial-basis element. All operands in a test share the active modulus."""

    @classmethod
    def field(cls, n, tail):
        cls.mod = checks.field(n, tail)
        cls.order = (1 << n) - 1

    def __init__(self, value):
        self.v = value

    def __add__(self, other):
        return Element(self.v ^ other.v)

    def __mul__(self, other):
        return Element(checks.pmul(self.v, other.v, self.mod))

    def __pow__(self, exponent):
        assert self.v or exponent >= 0
        return Element(checks.ppow(self.v, exponent % self.order, self.mod)
                       if self.v else int(exponent == 0))

    def __truediv__(self, other):
        return self * other**-1

    def __bool__(self):
        return bool(self.v)

    def __eq__(self, other):
        return self.v == other.v


ZERO, ONE = Element(0), Element(1)


def p(x):
    return x / (x + ONE)


def add(f, h):
    return [x+y for x, y in zip(f, h, strict=True)]


def mul(f, h):
    out = [ZERO]*len(f)
    for i, x in enumerate(f):
        if x:
            for j, y in enumerate(h[:len(f)-i]):
                if y:
                    out[i+j] = out[i+j] + x*y
    return out


def power(f, d):
    out = [ONE]+[ZERO]*(len(f)-1)
    while d:
        if d & 1:
            out = mul(out, f)
        d //= 2
        if d:
            f = mul(f, f)
    return out


def translated(f):
    return [f[0]+ONE] + f[1:]


def row(x, y, a, b):
    return add(mul(power(x, a), power(y, b)),
               mul(power(translated(x), a), power(translated(y), b)))


def value(x, y, a, b):
    return x**a*y**b + (x+ONE)**a*(y+ONE)**b


def expansion(x, y, a, b, q, m):
    """Solve F(X(t),y+t)=c coefficientwise, then directly evaluate the second row."""
    fx = value(x, y, a-1, b)
    assert fx and not value(y, x**q, a-1, b)
    xt, yt = [x]+[ZERO]*(m+1), [y, ONE]+[ZERO]*m
    for i in range(1, m+2):
        xt[i] = row(xt[:i+1], yt[:i+1], a, b)[i] / fx
    assert not any(row(xt, yt, a, b)[1:])
    phi = row(yt, power(xt, q), a, b)
    assert not any(phi[1:m])
    return phi[m], phi[m+1]


def critical_sample(a, b, k, xi, v):
    """Compare the formal series with the formulas in Sections 4, 6, 7 and 8."""
    r, E, q = gcd(a-1, b), (a-1) & -(a-1), 1 << k
    g = min(E, q)
    P, Q = (a-1)//(r*g), q*b//(r*g)
    assert xi**(r*P) == ONE
    V, W = v**P, xi*v**(-Q)
    Z = V**a*W**b
    if ONE in (V, W, Z):
        return None
    x, y, z = p(V), p(W), p(Z)
    if x in (y, z):
        return None
    c, M = value(x, y, a, b), value(y, x**q, a, b)
    assert c == (ONE+Z) / ((ONE+V)**a * (ONE+W)**b)
    assert M == ((ONE+W)**(a-1) * (ONE+V)**(q*b))**-1
    eta = xi**pow(q//g, -1, Element.order)
    A = (ONE+eta*v**(-b//r))**((a-1)//(r*E)) * (ONE+v**((a-1)//(r*E)))**(b//r)
    assert M == A**(-r*E*q//g)

    m, Y = g, y*(y+ONE)
    if E > q and z == y:
        m = E
        D = M*((x+y**(E//q))/(x+y))**q / Y**E
        C = D*(y+y**q)
    else:
        L = (y+z)/((x+z)*Y)
        C = D = ZERO
        if E == g:
            C, D = M*(y+y**E)/Y**E, M/Y**E
        if q == g:
            C, D = C+M*(y+x**q)*L**q, D+M*L**q
    if not (C and D):
        return None
    assert expansion(x, y, a, b, q, m) == (C, D)
    if E == q:
        assert C/D == y+z**q and D/M == ((x+y)/((x+z)*Y))**q
    delta = q*b*b-a*(a-1)
    if delta < 0 and (a-1) == r*E and -delta//r == (delta & -delta):
        assert M**(b//r) == c**E
        u, w = (x, z) if E == q else (z, x)
        assert C/D == y+w**q and D/M == ((y+u)/((u+w)*Y))**q
    if delta > 0 and r == 1 and delta == b*(delta & -delta):
        assert c == v**(a*P) / ((ONE+v**P)**a*(ONE+v**b)**(a//b*P))
    return (c.v, M.v), (x.v, y.v), (C**(m+1)/D**m).v


def six_points():
    # The exceptional critical fiber described in blocks/blocks.tex.
    Element.field(8, 27)
    groups = defaultdict(set)
    for i in range(2, 256):
        record = critical_sample(5, 3, 1, ONE, Element(i))
        if record:
            key, point, invariant = record
            if key == (163, 71):
                groups[invariant].add(point)
    assert len(groups) == 3
    for points in groups.values():
        x, y = min(points)
        assert points == {(x, y), (x ^ 1, y ^ 1)}
    print("Six critical points over (163, 71), grouped by invariant")
    for invariant, points in sorted(groups.items()):
        print(invariant, sorted(points))


def branch_samples():
    Element.field(20, 9)
    # (a, b, k, order of xi). The last case has Delta=0 and r=35.
    cases = [(11, 5, 1, 5), (13, 9, 3, 3), (7, 3, 1, 3),
             (9, 5, 3, 1), (19, 3, 3, 1), (35, 7, 3, 1),
             (5, 3, 1, 1), (33, 5, 5, 1), (3, 3, 1, 1),
             (9, 9, 3, 1), (33, 11, 5, 1), (33, 3, 7, 1),
             (9801, 3465, 3, 25)]
    total = 0
    for a, b, k, order in cases:
        xi = Element(2)**(Element.order//order)
        assert xi**order == ONE and all(xi**j != ONE for j in range(1, order))
        count = 0
        for i in range(2, 40):
            if critical_sample(a, b, k, xi, Element(i)):
                count += 1
            if count == 4:
                break
        assert count == 4, (a, b, k)
        total += count
    print("Formal series over F_(2^20)", total, "samples in", len(cases), "cases")


def certificate():
    p0 = 13
    d = (9 + (3 << ((3*pow(2, -1, p0)) % p0))) % (2**p0-1)
    assert d == 777
    assert all(allowed(n, p0) for n in [9, 3, 32, 24, 8, 23])
    checks.witness(p0, d, 7829, 1284, checks.field(p0, 27))
    print("Pole certificate for (9, 3, 3) verified in degree 13")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    certificate()
    six_points()
    branch_samples()
