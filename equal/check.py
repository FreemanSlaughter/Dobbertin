#!/usr/bin/env python3
"""Check the contracted-intersection families in a residual CSV from paths/extra.py.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu.
"""
import csv
from collections import Counter
from fractions import Fraction
from pathlib import Path
import sys


def valuation(q):
    """2-adic valuation of a nonzero rational."""
    n, d = q.numerator, q.denominator
    return (n & -n).bit_length() - (d & -d).bit_length()


def normal_form(A, B, C, den):
    """Return (s,t,l) for a common signed odd part, otherwise None."""
    a = A - den
    norm = a**3 + 2*B**3 + 4*C**3 - 6*a*B*C
    r, y, x = (Fraction(z*den, norm)
               for z in (a*a-2*B*C, 2*C*C-a*B, B*B-a*C))
    weights = (r, y, x, r+1)
    if not all(weights):
        return None
    if len({q / Fraction(2)**valuation(q) for q in weights}) != 1:
        return None
    if r < 0:
        r, y, x = -1-r, -y, -x
    l = valuation(1 + 1/r)
    i, j = 1+3*valuation(y/r), 2+3*valuation(x/r)
    s, t = abs(i-j), -min(i, j)
    assert t > 0 and l > 0 and s % 3 and (s+t) % 3 == 0
    assert r == Fraction(1, 2**l-1)
    assert y == r * Fraction(2)**((i-1)//3)
    assert x == r * Fraction(2)**((j-2)//3)
    return s, t, l


def classify(s, t, l):
    if s < 2*t:
        return "s < 2t"
    if s == 2*t:
        return "s = 2t" if l != t else "Kasami"
    if s != 2*t + 3*l:
        return "s > 2t"
    return "s = 2t + 3l"


def main(path):
    seen, counts = set(), Counter()
    with Path(path).open(newline="") as src:
        for row in csv.reader(src):
            key = tuple(map(int, row[:4]))
            pars = normal_form(*key)
            if pars is None:
                continue
            assert key not in seen
            seen.add(key)
            counts[row[-1], classify(*pars)] += 1
    print(Path(path).name)
    for (status, kind), n in sorted(counts.items()):
        print(f"{status:12s} {n:4d}  {kind}")
    print("Total covered:", sum(n for (_, kind), n in counts.items()
                                if kind != "Kasami"))


if __name__ == "__main__":
    if len(sys.argv) < 2 or not __debug__:
        raise SystemExit("usage: python3 check.py residual.csv [...]")
    for filename in sys.argv[1:]:
        main(filename)
