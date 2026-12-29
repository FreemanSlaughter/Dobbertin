#!/usr/bin/env python3
"""Exact checks of the two cuts of the four rows in negative.tex.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""

from collections import Counter
from itertools import product
from math import gcd

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")


def sign(x, y):
    """Sign of x + y sqrt(2), in integers."""
    if x * x > 2 * y * y:
        return (x > 0) - (x < 0)
    return (y > 0) - (y < 0)


def det(u, v):
    return u[0] * v[1] - v[0] * u[1]


def check_cut(rows, weights, chosen):
    """Find the form agreeing on the two chosen rows. Check the strict side."""
    i, j = chosen
    D = det(rows[i], rows[j])
    assert D
    for k in set(range(4)) - set(chosen):
        A, B = det(rows[k], rows[j]), det(rows[i], rows[k])
        x, y = (A * weights[i][s] + B * weights[j][s] - D * weights[k][s]
                for s in (0, 1))
        assert D * sign(x, y) > 0
    return abs(D)


def check(a, b, c, d):
    A, C = a*a - 2*b*b, c*c - 2*d*d
    E, delta = a*c - 2*b*d, a*d - b*c
    if not delta or gcd(A, C, E, delta) != 1 or sign(a, b)*sign(c, d) >= 0:
        return None
    H2 = max(E*E, 2*delta*delta)
    assert E*E - 2*delta*delta == A*C
    assert gcd(abs(A*C), H2) == (gcd(a, b)*gcd(c, d))**2
    rows = [(a, b), (2*b, a), (c, d), (2*d, c)]
    weights = [(-sign(u, v)*u, -sign(u, v)*v) for u, v in rows]
    for embedding, size in ((1, abs(A*C)), (-1, H2)):
        degree = 1
        for s in (1, -1):
            chosen = [i for i, (u, v) in enumerate(rows) if sign(u, embedding*v) == s]
            degree *= check_cut(rows, weights, chosen)
        assert degree == size
    if gcd(E, delta) == 1:
        if A*C == 1:
            assert E**2 == 1 + 2*delta**2 and abs(E) >= 3
            return "unit"
        if A*C < 0:
            assert (abs(A*C) + H2) % 2 == 1
            return "odd degree"
        assert gcd(A*C, H2) == 1 and 1 < A*C < H2
        return "small support"
    return "other contents"


def main():
    # Tuples, not distinct ratios, including generators of nontrivial content.
    odd, all_values = range(-15, 16, 2), range(-15, 16)
    counts = Counter(check(*t) for t in product(odd, all_values, odd, all_values))
    del counts[None]
    print("Checked", sum(counts.values()), "negative primitive tuples")
    for kind in sorted(counts):
        print(kind, counts[kind])


if __name__ == "__main__":
    main()
