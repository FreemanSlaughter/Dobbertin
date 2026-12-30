#!/usr/bin/env python3
"""Check the characteristic-cycle row identities and both explicit bounds."""
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import comb, factorial, gcd, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O, the checks require assertions.")

ROOT = Path(__file__).resolve().parent
LIMIT = 10


def add(*terms):
    out = {}
    for term in terms:
        for key, x in term.items():
            out[key] = out.get(key, 0) + x
    return {k: x for k, x in out.items() if x}


def scale(term, c):
    return {k: x*c for k, x in term.items() if x*c}


def times(*terms):
    result = {(0, 0): 1}
    for term in terms:
        out = {}
        for (j, k), x in result.items():
            for (l, t), y in term.items():
                if j+l <= 2 and k+t <= LIMIT:
                    key = (j+l, k+t)
                    out[key] = out.get(key, 0) + x*y
        result = {key: x for key, x in out.items() if x}
    return result


def power(term, n):
    return times(*([term]*n))


def restrict(term, m):
    return {k: x for k, x in term.items() if k[0] <= m}


def inverse(term):
    assert (0, 0) not in term
    unit = times()
    result = unit
    for _ in range(LIMIT+2):
        result = add(unit, times(result, term))
    assert times(result, add(unit, scale(term, -1))) == unit
    return result


def universal(N, h, m):
    z, D = {(1, 0): 1}, {(0, 1): 1}
    U = add(scale(z, N), scale(D, h))
    chern = [scale(power(z, j), (-1)**j*comb(m+1, j))
             for j in range(m+1)]
    if not m:
        return times(D, inverse(D)), 0
    if h == 1:
        return restrict(times(add(*chern), U, inverse(U)), m), 0
    # Recur on the projective bundle relation for the horizontal conormal.
    xi = [power(U, j+1) for j in range(m)]
    for k in range(m, LIMIT+2):
        xi.append(add(*(scale(times(chern[j], xi[k-j]), -1)
                        for j in range(1, m+1))))
    conormal = times(add(*chern), add(*xi))
    strata = []
    for j in range(1, m+2):
        for _ in combinations(range(m+1), j):
            cone = 2**(m+1-j)
            cover = (2*(N-1))**(m+1-j)
            assert cover == cone*(N-1)**(m+1-j)
            degree = h**(j-1)
            line = add(D, scale(z, Fraction(N, h)))
            base = times(power(z, m+1-j), power(D, j))
            strata.append(scale(times(base, inverse(line)), degree*(cover//cone)))
    return restrict(add(conormal, *strata), m), len(strata)


def row_checks():
    z, D = {(1, 0): 1}, {(0, 1): 1}
    cones = total = 0
    for N, h in product(range(3, 26, 2), (1, 2, 4, 8, 16, 32)):
        assert gcd(N, h) == 1
        U = add(scale(z, N), scale(D, h))
        Q = add(U, scale(z, -1))
        inv = inverse(scale(U, Fraction(1, h)))
        rows = []
        for m in range(3):
            R, n = universal(N, h, m)
            cones += n
            polynomial = ({}, U, add(U, power(U, 2), scale(times(z, U), -3)))[m]
            rational = scale(times(power(Q, m+1), inv), Fraction(1, h))
            assert R == restrict(add(polynomial, rational), m)
            rows.append(scale(times(power(z, 2-m), R), comb(3, m+1)))
            total += 1
        assert add(*rows) == add(U, times(U, U, inv))
    print(total, "row identities and", cones, "exceptional contributions")


STATES = list(product(range(3), repeat=6))


@lru_cache(None)
def tensor(weights):
    h = weights[2]
    assert weights[-1] == 1 and all(u % h == 0 for u in weights[:3])
    terms = {}
    for alpha in product(range(3), repeat=4):
        r = sum(alpha)
        if r == 0:
            continue
        n = factorial(r)*prod(w**t for w, t in zip(weights, alpha))
        d = h**max(0, r-2)*prod(factorial(t) for t in alpha)
        assert n % d == 0
        terms[alpha] = n//d
    return [terms.get((2-i-j-k, l, m, r), 0) for i, j, k, l, m, r in STATES]


def transform(data, axis, M):
    # Lexicographic ternary indexing. Preserve the other five indices.
    w = 3**(5-axis)
    result = []
    for pos in range(729):
        j = pos//w % 3
        i = pos-j*w
        result.append(sum(M[j][t]*data[i+t*w] for t in range(3)))
    return result


def cofactor(A):
    B = []
    for i in range(3):
        row = []
        r, s = (j for j in range(3) if j != i)
        for k in range(3):
            t, u = (j for j in range(3) if j != k)
            row.append((-1)**(i+k)*(A[r][t]*A[s][u]-A[r][u]*A[s][t]))
        B.append(row)
    det = sum(x*y for x, y in zip(A[0], B[0]))
    assert det
    for i, j in product(range(3), repeat=2):
        assert sum(A[t][i]*B[t][j] for t in range(3)) == det*(i == j)
    return B, det


def root(e, t):
    value = 1 << (12*e+t)
    k = 4096
    for bit in reversed(range(12)):
        u = k | (1 << bit)
        if u**e <= value:
            k = u
    assert k**e <= value < (k+1)**e
    return k


def certificate(row):
    p, x, y, z, e, a, b, s, scale, *data = row
    assert len(data) == 27 and 2 <= e < p and 0 < a < b < s
    assert gcd(p, e) == gcd(e, a, b, s) == 1
    slots = s, b, a, 0
    assert len({u % e for u in slots}) == 4
    translated = {(v*e) % p for v in (0, x, y, z)}
    assert any(translated == {(u+t) % p for u in slots} for t in translated)
    matrices = [[None]*6 for _ in range(e)]
    det2 = 1
    for i in range(e):
        for j, u in enumerate(slots[1:]):
            t = (i+u) % e
            R = root(e, t)
            H = 1 << (12+scale)
            G = [[data[9*j+3*r+c] * R**c * H**(2-c) for c in range(3)]
                 for r in range(3)]
            F, det = cofactor(G)
            matrices[i][3+j] = G
            matrices[(t-s) % e][j] = F
            det2 *= det**2
    norm = 1
    for i in range(e):
        A = tensor(tuple(1 << ((i+u)//e) for u in slots))
        for axis, M in enumerate(matrices[i]):
            A = transform(A, axis, M)
        norm *= sum(v*v for v in A)
    assert 0 < norm < det2 << p
    return (x, y, z), (10**6*det2 << p)//norm


def applications():
    with open(ROOT/"bases.csv", newline="", encoding="ascii") as fh:
        src = csv.reader(fh)
        next(src)
        cases = [list(map(int, row)) for row in src]
    assert [row[:9] for row in cases] == [
        [1289, 370, 483, 867, 70, 107, 120, 296, 4],
        [1289, 13, 264, 367, 88, 145, 175, 216, 3],
    ]
    ratios = [certificate(row) for row in cases]
    assert [r for _, r in ratios] == [72290856, 3103655793]
    print("Ratios in parts per million", ratios)


if __name__ == "__main__":
    row_checks()
    applications()
