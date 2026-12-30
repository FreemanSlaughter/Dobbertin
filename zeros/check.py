#!/usr/bin/env python3
"""Zero weights in the cubic residual samples.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Input is the seven-column residual CSV from paths/extra.py.
The optional second argument is the path to the residuals directory.
"""
import csv
from collections import Counter
from fractions import Fraction
from math import inf
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Enable assertions for verification.")

if len(sys.argv) not in (2, 3):
    raise SystemExit("usage: python3 check.py residual.csv [residuals-directory]")
here = Path(__file__).resolve().parent
sys.path.insert(0, sys.argv[2] if len(sys.argv) == 3 else str(here.parent / "residuals"))
from sample import reduced, cases


def two(value):
    return (value & -value) if value else inf


def part(v):
    return Fraction(two(v.numerator), two(v.denominator)) if v else inf


def inverse(key):
    a, b, c, d = key
    return reduced((d, 0, 0), (a, b, c))


def profile(key):
    A, B, C, den = key
    assert den > 0 and A % 2 and den % 2 and (B or C)
    a = A-den
    N = a**3 + 2*B**3 + 4*C**3 - 6*a*B*C
    x, y, r = (Fraction(den*v, N) for v in
               (B*B-a*C, 2*C*C-a*B, a*a-2*B*C))
    u, b, c = map(two, (a, B, C))
    return x, y, r, r+1, u, b, c


def classify(key):
    x, y, r, w, u, b, c = profile(key)
    zeros = (x, y, r, w).count(0)
    assert zeros in (1, 2)
    if zeros == 2:
        assert (not x or not y) and (not r or not w)
        coefficient = (1 if not r else -1)/(2*(x or y))
        assert coefficient.denominator % 2
        assert coefficient != part(coefficient)
        return "two vanishing weights"
    if (x*y == 0 and part(r) > 1) or not w:
        x, y, r, w, u, b, c = profile(inverse(key))
    e, h = min(b, 2*c*c), min(2*c, 2*b*b)
    m = min(u, e*h)

    def link(weight, direct, first, last):
        if direct < first*last:
            return direct*weight, True
        if direct > first*last:
            return first*r, w != last*weight
        return first*w, r != last*weight

    s, a0 = link(y, b, c, 2*c)
    t, a1 = link(x, 2*c, b, 2*b)
    if m < e*h:
        if not x or not y:
            assert a0 and a1 and s != m*x and t != m*y
            return "short critical weight"
        assert not r and w == 1
        if x != part(x) or y != part(y):
            return "short unequal odd parts"
        # y*theta and x*theta^2 are powers of theta.
        i = 1 + 3*(y.numerator.bit_length()-y.denominator.bit_length())
        j = 2 + 3*(x.numerator.bit_length()-x.denominator.bit_length())
        S, T = abs(i-j), -min(i, j)
        assert T > 0 and (S+T) % 3 == 0 and S % 3 and 0 < S < 2*T
        return "short contracted"
    if a0 and a1 and s != x and t != y and (s or t):
        return "full local action"
    if not x or not y:
        # r(1+xi)/xi = r + r theta^(3-nu)/(2d).
        d = r/(2*(x or y))
        assert part(r) == 1 and r != -1 and d == part(d) and d >= 1
        if r.denominator != 1:
            return "translated rational"
        return "common odd multiplier"
    assert not r
    # (1+n xi^2)/xi = theta^(3-nu)/(2d) + n d theta^nu.
    first, second = (y, x) if part(y) <= part(x) else (x, y)
    d = 1/(2*first)
    n = second/d
    assert d == part(d) and d >= 1 and part(n) >= 1
    if n.denominator != 1:
        return "translated rational"
    if n == part(n):
        return "pure power multiplier"
    return "integral multiplier"


def check(keys, total):
    counts = Counter()
    seen = set()
    for key in keys:
        other = inverse(key)
        canonical = min(key, other)
        assert canonical not in seen
        seen.add(canonical)
        kind = classify(key)
        assert kind == classify(other)
        counts[kind] += 1
    assert len(seen) == total
    print("Zero-weight classes", total)
    for kind, count in sorted(counts.items()):
        print(kind, count)


if __name__ == "__main__":
    with Path(sys.argv[1]).open(newline="") as src:
        check((tuple(map(int, row[:4])) for row in csv.reader(src)
               if row[-1] == "zero weight"), 1586)
    check((reduced(p, q) for _, p, q, label, _ in cases()
           if label == "zero"), 11842)
