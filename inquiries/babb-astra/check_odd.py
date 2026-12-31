"""Exact bound checks and sampled local expansions for odd-degrees.md.

Run with python3 -B check_odd.py. The samples test the stated low-degree
coefficients, leaving the geometric proof and uniform identities to the note.
"""
from fractions import Fraction
from math import comb
from random import Random


def check_bounds():
    assert Fraction(64, 49)**5 < 4
    assert Fraction(80, 39)**80 < 2**83
    assert Fraction(20, 9)**200 < 2**231
    right = Fraction("0.22")
    for j, width in [(4, "0.170"), (3, "0.190"), (2, "0.208")]:
        c = Fraction(width)
        assert (1-c)/j <= right
        right = (1+c)/j
        bound = (Fraction("0.06")*j + (Fraction("0.8")*j + 2)/300
                 + Fraction("4.15")*c)
        assert bound < 1
        print(f"j = {j}, upper bound {bound}")
    assert right >= Fraction(1, 2)
    # In Section 2 divide by A > 3 and use |v| < A.
    assert Fraction(2, 3) + 18 + Fraction("13.86") < Fraction(100, 3)
    assert Fraction(18, 3) + 14 < Fraction(100, 3)


def multiply(a, b):
    """Binary polynomial multiplication modulo X^8 + X^4 + X^3 + X + 1."""
    result = 0
    while a:
        if a & 1:
            result ^= b
        a >>= 1
        b <<= 1
        if b & 256:
            b ^= 0x11B
    return result


field = range(256)
mul = [[multiply(a, b) for b in field] for a in field]


class Jet(tuple):
    """Five coefficients in F_256[epsilon]/(epsilon^5)."""
    def __new__(cls, *coeffs):
        return tuple.__new__(cls, coeffs + (0,) * (5-len(coeffs)))

    def __add__(self, other):
        return Jet(*(x ^ y for x, y in zip(self, other)))

    def __mul__(self, other):
        result = [0]*5
        for i in range(5):
            for j in range(5-i):
                result[i+j] ^= mul[self[i]][other[j]]
        return Jet(*result)

    def __truediv__(self, other):
        inverse = mul[other[0]].index(1)
        result = [0]*5
        for i in range(5):
            z = self[i]
            for j in range(i):
                z ^= mul[result[j]][other[i-j]]
            result[i] = mul[z][inverse]
        return Jet(*result)

    def __pow__(self, n):
        if not n:
            return Jet(1)
        half = self ** (n//2)
        square = half * half
        return square * self if n % 2 else square


def check_sample(m, z, t, u, w):
    one = Jet(1)

    def h(x, degree=m):
        return x**degree + (x+one)**degree

    def row(x, y):
        return x**m*y + (x+one)**m*(y+one)

    den = h(z)
    if not den[0]:
        return False
    # Solve the first two rows directly, without using the trial solution.
    x0, x1, x2 = z, z+u, z+w
    y0 = z+t
    y1 = (row(x0, x1) + (y0+one)**m)/h(y0)
    y2 = (row(x1, x2) + (y1+one)**m)/h(y1)
    residual = (row(y2, y0) + row(x2, x0))/den
    if m % 4 == 1:
        expected = h(z, m-1)/den * t**2
        assert residual[:3] == expected[:3], (m, z, t, u, w)
    else:
        a, d, c = (h(z, m-i)/den for i in (1, 2, 3))
        A, B, C = c+a*d, c+a**3, Jet(comb(m+1, 4) % 2)*c
        assert A == (z*(z+one))**(m-3)/den**2
        cubic = (A*(u**3 + u**2*w + w**3)
                 + B*t*(u**2 + u*w + w**2) + C*t**3)
        assert residual == t*cubic, (m, z, t, u, w)
    return True


def check_expansions():
    assert all(1 in mul[x] for x in range(1, 256))
    rng = Random(341834)
    count = 0
    for m in range(3, 256, 2):
        for _ in range(8):
            z = Jet(rng.randrange(256))
            t, u, w = (Jet(0, rng.randrange(256)) for _ in range(3))
            count += check_sample(m, z, t, u, w)
    assert count == 992
    print(f"{count} local expansions passed, {8*127-count} zero denominators skipped")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so assertions are enabled.")
    check_bounds()
    check_expansions()
