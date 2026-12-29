"""Arithmetic audit of the degree, wild excess, signs, moments and errors."""

from fractions import Fraction as F
from itertools import product
from math import factorial, gcd, prod


def sign(p):
    """Multiply the signs of the disjoint cycles, checking bijectivity."""
    seen = set()
    sg = 1
    for i in p:
        if i in seen:
            continue
        k = i
        n = 0
        while k not in seen:
            seen.add(k)
            n += 1
            k = p[k]
        assert k == i
        if n % 2 == 0:
            sg = -sg
    return sg


def direct(A, B, l, u):
    """List the kernel, apply the actual cyclic shift and count cycles."""
    g = gcd(A, B)
    a, b = A // g, B // g
    q = 2**u
    C = abs(a**l - (-1) ** l * q * b**l)
    # Direct label count via exponent lattice modulo g*C; residual kernel projected.
    Z = g * C
    h = -a * pow(b, -1, C) if C > 1 else 0
    rotation = (
        h ** pow(u, -1, l) * pow(2, -((u * pow(u, -1, l) - 1) // l), C) % C
        if C > 1
        else 0
    )
    table = set()
    for x in range(C):
        base = [x * pow(rotation, i, C) % C for i in range(l)]
        for vec in product(range(g), repeat=l):
            v = tuple(y + t * C for y, t in zip(base, vec))
            assert all(
                (A * v[i] + (B << ((i + u) // l)) * v[(i + u) % l]) % Z == 0
                for i in range(l)
            )
            table.add(v)
    assert len(table) == abs(A**l - (-1) ** l * (2**u) * B**l)

    def shift(v, m):
        return v[1:] + (2 * v[0] % m,)

    sg = sign({v: shift(v, Z) for v in table})
    if A**l > q * B**l:
        sg *= sign({v: shift(v, A) for v in product(range(A), repeat=l)})
    else:
        sg *= (-1) ** (u == 2)
    return sg


def WZ(l, u, H, j):
    """Expand the degree series for the point bound in density, Theorem 1."""
    K = 2 * H + 1
    z = [2] * ((2 * j - 1) * (l + 2 * u)) + [H] * (2 * l * (j - 1)) + [K] * (j * l)
    c = [1] + [0] * l
    for d in z:
        for i in range(1, l + 1):
            c[i] += (d - 1) * c[i - 1]
    b = l + 1 + prod(z) * sum(c)
    B = (
        l
        + 1
        + (2 * K) ** l
        * 3 ** ((2 * j - 1) * (l + 2 * u))
        * (2 * H) ** (2 * l * (j - 1))
        * (2 * K) ** (j * l)
    )
    assert b <= B


def check():
    n = signs = betti = 0
    for l in range(3, 14):
        for u in range(1, 12):
            if gcd(u, l) != 1:
                continue
            q = 2**u
            L = l - 1
            U = (2**L + 2 * (-1) ** L) // 3
            V = U - (-1) ** L
            for A in range(1, 56, 2):
                for B in range(1, 56, 2):
                    g = gcd(A, B)
                    a = A // g
                    b = B // g
                    E = (A + 1) & (-A - 1)
                    J = min(E, q)
                    s, t = a**L, q * b**L
                    R, T = A * s, B * t
                    P, r = max(R, T), min(R, T)
                    C = abs(A**l - (-1) ** l * q * B**l)
                    M, m = max(A**l, q * B**l), min(A**l, q * B**l)
                    N = (2**L) * M + (-1) ** L * m
                    assert (
                        2 * C + (2**l - 2) * M == 2 * N
                        and N >= 9
                        and N > 1 + (J - 1) ** 2
                    )
                    assert (C - 1) // 2 <= N - 2
                    if J >= 4 and max(C, A**l) < 5500:
                        sg = direct(A, B, l, u)
                        want = -1 if (R > T and u == 2) or (R < T and A % 8 == 3) else 1
                        assert sg == want
                        signs += 1
                    assert N == g**L * (U * (R + T) + V * (2 * P - r))
                    z = U * (R + T - min(s, t)) + 2 * V * P
                    w = U * (min(E * s, t) - min(s, t)) + 2 * V * min(s, max(0, T - R))
                    if T == R + s and L % 2 == 1:
                        w += 4 * R
                    assert min(z, N // g**L) > w
                    n += 1
            for H in (2, 4, 6, 12, 16, 24):
                for j in (1, 2, 3, 5, 9):
                    WZ(l, u, H, j)
                    betti += 1
    assert F(1, 3) + F(5, 6 * 64) + F(1, 4096) < F(35, 100)
    assert F(1, 16) - F(3, 16 * 64) - F(1, 4096) > F(1, 20)
    assert sum(
        F((-1) ** (j - 1) * (1 + (j == 9)), 2 * factorial(j)) for j in range(1, 10)
    ) == F(45877, 145152)
    assert sum(
        F((-1) ** (j - 2) * (1 + (j == 9)), 2 ** (j + 1) * factorial(j - 2))
        for j in range(2, 10)
    ) == F(10869, 143360)
    assert (n, signs, betti) == (63504, 101, 2430)
    print(
        f"Checked {n:,} boundary parameters, {signs} sign permutations, {betti:,} degree expansions."
    )
