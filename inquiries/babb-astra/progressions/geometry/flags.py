#!/usr/bin/env python3
"""Exact transfer bounds for four-term progressions using cyclic flags."""
from functools import cache
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
STATES = list(product(range(3), repeat=3))


@cache
def transfer(c):
    """Each state gives contributions already assigned to the next three sites."""
    rows = []
    for u, v, w in STATES:
        row = {}
        for powers in product(range(3-u), range(3-v), range(3-w), range(3)):
            a, b, e, f = powers
            if not sum(powers) or not c[2-u-a]:
                continue
            coeff = factorial(sum(powers)) // prod(map(factorial, powers))
            j = STATES.index((v+b, w+e, f))
            row[j] = row.get(j, 0) + coeff * c[2-u-a]
        rows.append(tuple((j, x) for j, x in row.items() if x))
    return rows


@cache
def step(c, delta):
    return tuple(tuple((j, a << (delta * sum(STATES[j]))) for j, a in row)
                 for row in transfer(c))


@cache
def coefficient(c, ell, s):
    mat = [[int(u == v) for v in STATES] for u in STATES]
    for i in reversed(range(ell)):
        delta = (i + 1) * s // ell - i * s // ell
        mat = [[sum(a * mat[j][k] for j, a in row)
                for k in range(len(STATES))] for row in step(c, delta)]
    return sum(mat[j][j] for j in range(len(STATES)))


@cache
def bound(ell, s):
    a = coefficient((1, -1, 0), ell, s)
    b = coefficient((0, 1, 0), ell, s)
    d = coefficient((0, 0, 1), ell, s)
    assert min(a, b) > 0 and d == 0
    return a + 2*b + 3*d


def candidates(n, t):
    for ell in range(2, n // 5 + 1):
        s = min(ell*t % n, -ell*t % n)
        if gcd(ell, s) == 1 and s and ell * s < n:
            b = bound(ell, s)
            if (b - 4)**2 * (1 << n) < ((1 << n) - 1)**2:
                yield b, ell, s


def solved():
    for n, t in cases():
        answer = min(candidates(n, t), default=None)
        if answer:
            b, ell, s = answer
            yield n, t, ell, s, b


def cases():
    with (HERE / 'remaining.csv').open(newline='') as stream:
        reader = csv.reader(stream)
        assert next(reader) == ['n', 't']
        yield from (tuple(map(int, row)) for row in reader)


if __name__ == '__main__':
    print('n,t,ell,s,bound')
    for row in solved():
        print(*row, sep=',')
