#!/usr/bin/env python3
"""Exact checks for pairs.tex using the Python standard library only."""

import csv
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run the verification without -O.")

HERE = Path(__file__).resolve().parent


def remainder(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def polynomial_gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def multiply(x, y, f):
    out = 0
    while y:
        bit = y & -y
        out ^= x << (bit.bit_length() - 1)
        y ^= bit
    return remainder(out, f)


def power(x, e, f):
    assert e >= 0
    result = 1
    for b in bin(e)[2:]:
        result = multiply(result, result, f)
        if b == '1':
            result = multiply(result, x, f)
    return result


def irreducible(f):
    n = f.bit_length() - 1
    z = 2
    for i in range(1, n + 1):
        z = multiply(z, z, f)
        if i <= n // 2 and polynomial_gcd(f, z ^ 2) != 1:
            return False
    return z == 2


@cache
def field(n):
    for t in range(1, 1 << n, 2):
        f = (1 << n) | t
        if irreducible(f):
            return f
    raise AssertionError("No irreducible polynomial")


def dot(x, y, f):
    return multiply(x[0], y[0], f) ^ multiply(x[1], y[1], f)


def vector(x, m, f):
    return power(x, m, f), power(x ^ 1, m, f)


def check_triangle(points, m, R, f):
    assert all(2 <= p < (1 << (f.bit_length() - 1)) for p in points)
    t, u, z = (vector(p, m, f) for p in points)
    tr, ur = (tuple(power(x, R, f) for x in p) for p in (t, u))
    assert t != (0, 0) and u != tr and z != ur
    assert dot(t, u, f) == dot(u, z, f) == dot(z, tr, f) == 1


def certificate():
    with (HERE / 'overlap.csv').open(encoding='ascii', newline='') as stream:
        rows = csv.reader(stream)
        assert next(rows) == ['n', 'tail', 't', 'u', 'z']
        n, low, t, u, z = map(int, next(rows))
        assert next(rows, None) is None
    assert (n, low) == (12, 9)
    f = (1 << n) | low
    assert irreducible(f)
    assert (t, u, z) == (1186, 2434, 3360)
    check_triangle((t, u, z), 5, 1, f)
    print("Verified the untwisted fifth-power triangle over F_(2^12).")


def norm_tests():
    cases = 0
    for r in range(2, 7):
        M = 1 << r
        f = field(2*r)
        sub = [x for x in range(M*M) if power(x, M, f) == x]
        assert len(sub) == M
        lookup = {vector(t, M+1, f): t for t in range(2, M*M)}

        def trace(x):
            out = 0
            for _ in range(r):
                out ^= x
                x = multiply(x, x, f)
            assert out in (0, 1)
            return out

        # Check both directions of the norm parametrization exhaustively.
        for D in sub:
            if D == 1:
                continue
            inv = power(D ^ 1, M-2, f)
            scale = multiply(inv, inv, f)
            for T in sub:
                assert ((T, T ^ D) in lookup) == bool(trace(multiply(scale, T, f)))

        # Try every allowed middle vector and every nontrivial automorphism.
        for a in range(1, r):
            R = 1 << a
            candidates = [u for u in sub if trace(u) and power(u, R, f) != u]
            assert candidates
            for U in candidates:
                D = power(U, M-2, f)
                inv = power(D ^ 1, M-2, f)
                h = multiply(D, multiply(inv, inv, f), f)
                valid = 0
                for x in sub:
                    y = power(x, R, f) ^ 1 ^ power(U, R+1, f)
                    if not trace(multiply(h, x, f)) or not trace(multiply(h, y, f)):
                        continue
                    t, z = multiply(D, x, f), multiply(D, y, f)
                    points = (lookup[t, D ^ t], lookup[U, U], lookup[z, D ^ z])
                    check_triangle(points, M+1, R, f)
                    valid += 1
                    cases += 1
                assert valid == (M//2 if power(h, R, f) == h else M//4)
        if r >= 3:
            t = next(x for x in sub if power(x, 4, f) != x)
            v = vector(t, M+1, f)
            u = next(x for w, x in lookup.items() if w != v and dot(w, v, f) == 1)
            check_triangle((t, u, t), M+1, 1, f)
            cases += 1
    print("Checked", cases, "additional norm triangles and the trace test through r=6.")


def exceptional_identity():
    # Polynomials in w over F4 use a dictionary of nonzero coefficients.
    mod = 0b111

    def add(*terms):
        z = {}
        for term in terms:
            for i, a in term.items():
                z[i] = z.get(i, 0) ^ a
        return {i: a for i, a in z.items() if a}

    def product_poly(f, g):
        return add(*({i+j: multiply(a, b, mod)} for i, a in f.items()
                     for j, b in g.items()))

    def pow_poly(f, d):
        z = {0: 1}
        for _ in range(d):
            z = product_poly(z, f)
        return z

    # S = w^8+w+1. X = S*x, E = S*(x+y+1).
    S = {8: 1, 1: 1, 0: 1}
    for theta in (2, 3):
        X = add(product_poly({0: theta ^ 1}, S), {1: 1})
        E = add(S, {0: 1})
        den = add(pow_poly(X, 2), product_poly(E, X), pow_poly(E, 2))
        num = add(den, product_poly(E, S), pow_poly(S, 2))
        t = {1: 1, 0: theta}
        u = {1: 1, 0: theta ^ 1}
        assert den == product_poly(u, pow_poly(t, 8))
        assert num == product_poly(t, pow_poly(u, 8))
        assert gcd(7, 9) == 1
    for r, s in product(range(1, 161), repeat=2):
        if r == s:
            continue
        m, v = (1 << r) + 1, (1 << s) + 1
        if (v*v) % m == (m*m) % v == 0:
            assert {m, v} == {3, 9}
    print("Checked both exceptional polynomial identities and the divisibility reduction.")


def betti(ell, u, w):
    # Independent expansion by Newton sums of power sums versus a shifted
    # binomial convolution. Compare all individual coefficients as well.
    d = w - 1
    degree = 4**u * d**ell
    raw = [1]
    shifted = []
    total = 0
    for i in range(ell + 1):
        if i:
            z = sum((2*u*2**j + ell*d**j)*raw[i-j] for j in range(1, i+1))
            assert z % i == 0
            raw.append(z//i)
        shifted.append(sum(comb(2*u+j-1, j) * comb(ell+i-j-1, i-j)
                           * (d-1)**(i-j) for j in range(i+1)))
        a = sum((-1)**j * comb(2*u+ell+i, j)*raw[i-j] for j in range(i+1))
        assert a == sum((-1)**j * shifted[i-j] for j in range(i+1))
        total += degree*a - (i != 0)*(-1)**i
    assert total == ell % 2 + degree*sum(shifted[ell::-2])
    ratio = Fraction(100*(w-1)*(w-2), 21)
    assert total - 3 < ratio**ell * Fraction(1600, 289)**u
    k = 0
    while (1 << k) < ratio**2:
        k += 1
    assert (total-3)**2 < 2**(k*ell + 5*u)
    if w == 4:
        assert k == 10


def arithmetic():
    assert Fraction(1600, 289)**2 < 2**5
    setups = 0
    for ell, a, r, w in product(range(2, 19), (0, 1, 3, 8, 17), (1, 5, 11),
                                 (4, 5, 6, 7, 8, 10, 12, 16)):
        betti(ell, ell*r+a, w)
        setups += 1
    print("Verified all Betti coefficients and bounds in", setups, "test presentations.")

    for r, a in product(range(2, 101), range(1, 101)):
        d = (1+(1 << r)) * (1+(1 << a))
        assert d.bit_count() == (3 if a == r else 4) and d not in (13, 57)
        b = d - 3
        h = 11 + 5*(r+a)
        q = 1 << h
        assert 16*d**4 < q
        assert q + 1 > 3*b and (q+1-3*b)**2 > (b-1)**2*(b-2)**2*q

    assert all(Fraction(d, 50) + Fraction(5, d) < 1 for d in range(6, 10))
    for d in range(11, 320):
        for j in range(1, d//2 + 1):
            if gcd(j, d) != 1:
                continue
            assert gcd(d+j, d-j) <= 2
            assert 3*d*d <= 4*(d+j)*(d-j)
            assert 2*(d+j) <= 3*d
    for n in range(3, 250):
        for l in range(1, 32):
            for t in range(n):
                a = l*t % n
                k = (l*t-a)//n
                c = gcd(l, a, k)
                g = gcd(l//c, a//c)
                assert n % g == 0 and gcd(k//c, g) == 1
                assert l//g//c == l//gcd(l, a)
                assert (l//g//c * t - a//g//c) % (n//g) == 0
    print("Checked Hasse-Weil, order inequalities and subfield gcd arithmetic.")


if __name__ == '__main__':
    certificate()
    exceptional_identity()
    norm_tests()
    arithmetic()
