#!/usr/bin/env python3
"""Exact checks of the ruled-surface classes and the degree-1229 example."""
from csv import reader
from fractions import Fraction
from itertools import product
from math import factorial, gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O, all checks require assertions.")


ROOT = Path(__file__).resolve().parent
DEGREE = 1229
COUNT = 88
U = (0, 171, 173, 208)
ALL = tuple(product(range(3), repeat=4))
D = 1 << 32
FOUR = range(4)


def ceiling(x, denominator):
    return -(-x//denominator)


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


def edges():
    F, G = {}, {}
    determinant = 1
    with open(ROOT/"edges.csv", newline="", encoding="ascii") as fh:
        src = reader(fh)
        next(src)
        for row in src:
            i, u, *data = map(int, row)
            assert 0 <= i < COUNT and u in U and (i, u) not in G
            assert len(data) == 9
            mat = [data[j:j+3] for j in range(0, 9, 3)]
            dual, det = cofactor(mat)
            G[i, u] = mat
            F[(i+u) % COUNT, u] = dual
            determinant *= det
    assert len(G) == len(F) == 4*COUNT
    return G, F, determinant


def polynomial(i):
    weights = tuple(1 << ((i+u)//COUNT) for u in U)
    h = weights[1]
    T = []
    for k in ALL:
        m = sum(k)
        if m < 2:
            value = prod(w**a for w, a in zip(weights, k)) if m else 0
        else:
            # Expand W^(m-1) (W-z_i), the latter choosing any positive slot.
            numerator = (factorial(m-1) * (m-k[0])
                         * prod(w**a for w, a in zip(weights, k)))
            denominator = h**(m-2) * prod(factorial(a) for a in k)
            assert numerator % denominator == 0
            value = numerator//denominator
        T.append(value)
    return T


def binary(tensor, matrices):
    for j, M in enumerate(matrices):
        stride = 3**(3-j)
        out = []
        for k, a in enumerate(ALL):
            t = k-stride*a[j]
            out.append(sum(tensor[t+v*stride]*M[a[j]][v] for v in range(3)))
        tensor = out
    mass = [0]*16
    for x, a in zip(tensor, ALL):
        mask = sum(1 << j for j in FOUR if a[j])
        mass[mask] += x*x
    assert mass[0]
    normalized = []
    for square in mass:
        n = square * D**2
        v = isqrt(n//mass[0])
        if v*v*mass[0] < n:
            v += 1
        assert v*v*mass[0] >= n
        normalized.append(v)
    return normalized, mass[0]


def relabel():
    assert gcd(COUNT, DEGREE) == gcd(COUNT, *U) == 1
    support = (0, 12, 431, 668)
    image = {(-COUNT*t) % DEGREE for t in support}
    assert any({(i+s) % DEGREE for s in U} == image for i in image)
    G, F, det = edges()
    rows, cols = {}, {}
    factor = 1
    for i in range(COUNT):
        r = 43*i % COUNT
        c = 43*(i-171) % COUNT
        rows[r], a = binary(polynomial(i), [G[i, u] for u in U])
        cols[c], b = binary([int(sum(a) == 2) for a in ALL],
                            [F[i, u] for u in U])
        factor *= a*b
        assert [43*(i+u-171) % COUNT for u in U] == [
            (r+d) % COUNT for d in (39, 0, -2, 7)]
    assert len(rows) == len(cols) == COUNT
    return rows, cols, factor, det**2


def local_matrix(row, col):
    # At one site take a pair of copies. Sum each weak index once.
    # A double index a=2*a_1+a_2 uses one bit in each copy.
    def doubled(A):
        Q = {}
        for i, j, k in product(FOUR, repeat=3):
            Q[i, j, k] = sum(
                A[w+2*(k//2)+4*(i//2)+8*(j//2)] *
                A[w+2*(k % 2)+4*(i % 2)+8*(j % 2)]
                for w in (0, 1))
        return Q

    left, right = doubled(row), doubled(col)
    result = [[0]*16 for _ in range(16)]
    for a, d, r, b in product(FOUR, repeat=4):
        n = sum(left[a, b, k]*right[r, d, k] for k in FOUR)
        result[4*r+b][4*a+d] = ceiling(n, D**3)
    return result


# Pack vectors in base 2^96. A table cell after rounding has < 48 bits.
OCTETS = 12
WIDTH = 8*OCTETS
CELL = 1 << WIDTH
LANES = 4**7
ONES = ((1 << (WIDTH*LANES))-1)//(CELL-1)
ADD = (D-1)*ONES
LOW = ((1 << 64)-1)*ONES
OVER = LOW ^ (((1 << 48)-1)*ONES)
DIAG = {0, 3}
END = [sum(4**j*x for j, x in enumerate(a))
       for a in product(DIAG, repeat=7)]


def advance(state, M):
    """Shift two queues of lengths 2 and 7, replacing both oldest pairs.

    The high two indices in the state are the old heads a,d.
    Each packed vector has base-four index (t,j,k_2,...,k_6),
    where t is the rest of the short queue and j,... that of the long one.
    Multiplication by M produces labels r,b. The next heads are t,j.
    The remaining indices then become (r,k_2,...,k_6,b).
    """
    merged = []
    for row in M:
        # An old cell is < 2^48. No multiply or sum can carry out.
        assert min(row) >= 0 and max(row) < (1 << 40)
        dot = sum(c*x for c, x in zip(row, state))
        rounded = ((dot + ADD) >> 32) & LOW
        assert not (rounded & OVER)
        merged.append(rounded.to_bytes(OCTETS*LANES, "little"))
    out = [bytearray(OCTETS*LANES) for _ in range(16)]
    size = 4**5 * OCTETS
    for rb, raw in enumerate(merged):
        r, b = divmod(rb, 4)
        for tj in range(16):
            data = raw[tj*size:(tj+1)*size]
            for byte in range(OCTETS):
                offset = 4*r*size+b*OCTETS+byte
                out[tj][offset:4*(r+1)*size:4*OCTETS] = data[byte::OCTETS]
    return [int.from_bytes(x, "little") for x in out]


def contraction(rows, cols, group):
    boundary = sum(1 << (WIDTH*i) for i in END)
    selected = [4*i+j for i in DIAG for j in DIAG]
    state = [D*boundary if a in selected else 0 for a in range(16)]
    for j in group:
        state = advance(state, local_matrix(rows[j], cols[j]))
    return sum((state[a] >> (WIDTH*k)) & (CELL-1) for a in selected for k in END)


def class_tests():
    """Evaluate the universal row identities with D specialized to rationals.

    Use the basis (1,H,phi,H*phi), phi=Nf.
    """
    def add(*terms):
        return tuple(map(sum, zip(*terms)))

    def scale(term, n):
        return tuple(n*t for t in term)

    def times(*terms):
        a, b, c, d = 1, 0, 0, 0
        for x, y, z, w in terms:
            a, b, c, d = a*x, a*y+b*x, a*z+c*x, a*w+d*x+b*y+b*z+c*y
        return a, b, c, d

    def reciprocal(x):
        t = Fraction(1, x[0])
        u = scale((0, *x[1:]), -t)
        out = scale(add(one, u, times(u, u)), t)
        assert times(out, x) == one
        return out

    def quotient(U, h):
        return reciprocal(add(one, scale(U, Fraction(-1, h))))

    one, H, phi, point = [(1, 0, 0, 0), (0, 1, 0, 0),
                          (0, 0, 1, 0), (0, 0, 0, 1)]
    E = add(H, scale(phi, -1))
    trials = 0
    for N, h, numerator in product(range(3, 24, 2), (1, 2, 4, 8, 16, 32),
                                   range(-5, 6)):
        d = Fraction(numerator, 13)
        f = scale(phi, Fraction(1, N))
        V = scale(one, d)
        U = add(H, scale(V, h))
        c1 = add(scale(H, -2), scale(f, N-2))
        c2 = scale(times(f, H), 4)
        adj = add(U, times(U, U), times(c1, U))
        residual = scale(quotient(U, h), h**2 * d**3)
        branches = scale(times(f, quotient(U, h)), 2*(N-1)*h*d*d)
        exceptional = scale(times(E, add(phi, scale(V, h))), d/(1-d))
        full = add(adj, residual, branches, exceptional)
        fiber = add(U, scale(quotient(U, h), h*d*d))
        if h == 1:
            assert full == times(add(one, c1, c2), U, quotient(U, 1))
            assert times(f, fiber) == times(
                f, add(one, scale(H, -2)), U, quotient(U, 1))
        boundary = scale(times(E, add(one, scale(f, -2))), d/(1-d))
        corners = scale(times(E, f), 2*d/(1-d))
        a, b, c, r = add(full, scale(times(f, fiber), 2), boundary, corners)
        expected = add(U, scale(times(U, quotient(U, h)), h*d))
        assert (a, b+c, 0, r) == expected
        trials += 1
    print("Ruled-surface comparisons", trials)


def check():
    class_tests()
    rows, cols, factor, det2 = relabel()
    parts = (range(30), range(30, 59), range(59, 88))
    assert [j for part in parts for j in part] == list(range(COUNT))
    results = []
    for part in parts:
        assert all((j+39) % COUNT not in part for j in part)
        assert all(((j+d) % COUNT in part) == (j+d in part)
                   for j in part for d in (-2, 7))
        n = contraction(rows, cols, part)
        print("Group", part.start, "through", part.stop-1, n, flush=True)
        results.append(n)
    ratio = ((10**6*det2*D**3) << DEGREE)//(factor*prod(results))
    assert results == [5745680618, 5754136627, 5737758595]
    assert ratio == 1216449 > 10**6
    print("Ratio in parts per million", ratio)


if __name__ == "__main__":
    check()
