#!/usr/bin/env python3
"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Run with Python 3.10+ on the output of ./census misses.csv.
Only the standard library is used. Leave assertions enabled.
"""
import csv
from collections import Counter
from fractions import Fraction
from math import inf
from pathlib import Path
import sys


def two(x):
    return x & -x if x else inf


def minus(u, v):
    return tuple(x - y for x, y in zip(u, v))


def times(k, u):
    assert isinstance(k, int)
    return tuple(k * x for x in u)


def det(u, v, w):
    a, b, c = u
    d, e, f = v
    g, h, i = w
    return a*(e*i-f*h) + b*(f*g-d*i) + c*(d*h-e*g)


def obstruction_list(A, B, C, den):
    """R=(A+B*theta+C*theta^2)/den. Return the dependent checks."""
    assert den > 0 and A % 2 and den % 2 and (B or C)
    Q0, Q1, Q2 = (den, 0, 0), (0, den, 0), (0, 0, den)
    P2 = (2*B, 2*C, A)
    D0 = (A-den, B, C)
    D1 = (2*C, A-den, B)
    u, b, c = map(two, D0)
    e, h = min(b, 2*c*c), min(2*c, 2*b*b)
    m = min(u, e*h)
    K = m if m < e*h else 1
    checks = []

    def visit(source, target, direct, first, last):
        if direct < first*last:
            T, p = target, direct
        elif direct > first*last:
            T, p = Q2, first
            checks.append(minus(P2, times(last, target)))
        else:
            T, p = P2, first
            checks.append(minus(Q2, times(last, target)))
        checks.append(minus(times(p, T), times(K, source)))
        checks.append(times(m-1, source) if K > 1 else T)

    visit(Q0, Q1, b, c, 2*c)
    visit(Q1, Q0, 2*c, b, 2*b)

    # The row vectors are scaled by den. This common scale cancels.
    W = next(v for v in (Q0, Q1, Q2) if det(D0, D1, v))
    norm = det(D0, D1, W)
    dependent = set()
    for U in checks:
        if det(D0, D1, U):
            continue
        x = Fraction(det(U, D1, W), norm)
        y = Fraction(det(D0, U, W), norm)
        assert all(x*r + y*s == t for r, s, t in zip(D0, D1, U))
        dependent.add((x, y))
    return sorted(dependent)


def dyadic(x):
    return x.denominator == two(x.denominator)


def joined(constraints, labels):
    """Join left a to right b iff every obstruction is avoided."""
    vertices = [(i, a) for i in (0, 1) for a in labels]
    links = {v: set() for v in vertices}
    for a in labels:
        for b in labels:
            if all(not dyadic(a*x + b*y) for x, y in constraints):
                links[0, a].add((1, b))
                links[1, b].add((0, a))
    for a in labels:
        seen, todo = set(), [(0, a)]
        while todo:
            v = todo.pop()
            if v in seen:
                continue
            seen.add(v)
            todo.extend(links[v] - seen)
        if (1, a) in seen:
            return True
    return False


def stage(constraints):
    if not constraints:
        return 0  # original components at the identity intersection
    if all(not dyadic(x + y) for x, y in constraints):
        return 1  # common label one
    if any(dyadic(x) and dyadic(y) for x, y in constraints):
        return 5  # this one condition fails on every translate
    if joined(constraints, (-1, 0, 1)):
        return 2
    if joined(constraints, (-1, 0, 1, 2)):
        return 3
    if all(not dyadic(x) and not dyadic(y) for x, y in constraints):
        return 4  # The edges (0,1) and (1,0) are both present.
    return 6


def main():
    assert __debug__
    if len(sys.argv) not in (2, 3):
        raise SystemExit("usage: python3 translates.py misses.csv [remaining.csv]")
    counts = Counter()
    seen = set()
    remaining = []
    with Path(sys.argv[1]).open(newline='') as f:
        for line in csv.reader(f):
            A, B, C, den, code = map(int, line)
            key = (A, B, C, den)
            assert key not in seen and 1 <= code <= 5
            seen.add(key)
            s = stage(obstruction_list(*key))
            counts[s] += 1
            if s >= 5:
                remaining.append((*key, code, s))
    print("Input:", len(seen))
    names = ("Identity intersection", "Common label 1",
             "Three labels", "Four labels", "Two-step shift", "Forced equality",
             "Unresolved graph")
    for i, name in enumerate(names):
        print(f"{name}: {counts[i]}")
    print("New successes:", len(seen) - len(remaining))
    print("Remaining:", len(remaining))
    assert len(seen) == 12938
    assert [counts[i] for i in range(7)] == [1438, 6635, 704, 12, 8, 4129, 12]
    if len(sys.argv) == 3:
        with Path(sys.argv[2]).open("w", newline="") as f:
            csv.writer(f, lineterminator="\n").writerows(remaining)


if __name__ == "__main__":
    main()
