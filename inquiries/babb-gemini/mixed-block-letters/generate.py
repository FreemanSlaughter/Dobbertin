#!/usr/bin/env python3
"""A single increasing branch for A=5, B=3, ell=5, q=4.

Each nonnegative integer is a binary power series, low coefficient first.
Write the certificate to stdout. The verifier uses the defining equations.
"""
import csv
import sys

ORDERS = (81, 108, 144, 192, 256, 324)
HALF = (ORDERS[0] + 1) // 2
PREC = 12 * HALF + 1


def mul(a, b, r):
    mask = (1 << r) - 1
    a, b = a & mask, b & mask
    if a.bit_count() < b.bit_count():
        a, b = b, a
    out = 0
    while b:
        low = b & -b
        b ^= low
        out ^= a << (low.bit_length() - 1)
    return out & mask


def power(a, n, r):
    if n < 0:
        assert a & 1
        n %= 1 << r.bit_length()
    p = 1
    while n:
        if n & 1:
            p = mul(p, a, r)
        a = mul(a, a, r)
        n >>= 1
    return p


def div(a, b, r):
    return mul(a, power(b, -1, r), r)


def root(a, n, r):
    assert a & n & 1
    return power(a, pow(n, -1, 1 << r.bit_length()), r)


def lift(X, x, y):
    # X and Y are leading units of successive reciprocal coordinates.
    Y = 1
    h = power(1 ^ (X << x), 5, PREC + x)
    f = power(X, 5, PREC)
    for _ in range(PREC + 1):
        g = power(1 ^ (Y << y), 3, PREC + x)
        bracket = (h ^ g) >> x
        rhs = div(mul(f, g, PREC), bracket, PREC)
        nxt = root(rhs, 3, PREC)
        if nxt == Y:
            return Y
        Y = nxt
    raise ArithmeticError("unconverged lift")


def descend(value, w):
    # Express a translation-invariant series as a polynomial in w.
    out = 0
    while value:
        d = (value & -value).bit_length() - 1
        assert d % 2 == 0
        value ^= power(w, d // 2, PREC)
        out ^= 1 << (d // 2)
    return out


def residue(rho, j):
    r = 6 * HALF + 1
    odd = 2 * ((1 << (r + 1)) - 1) // 3
    derivative = (rho & odd) >> 1
    out = 0
    for b in range((j + 1) // 2, 3 * HALF + 1):
        term = mul(power(rho, -b-1, r), derivative, r)
        out |= ((term >> (2*b-j-1)) & 1) << b
    return out


def rows():
    X = 1
    for i in range(4):
        X = lift(X, ORDERS[i], ORDERS[i+1])
        yield f"X{i+1}", PREC, X
    x, y = ORDERS[4:]
    h = power(1 ^ (X << x), 5, PREC + x)
    g = power(1 ^ (1 << y), 3, PREC + x)
    t = div(mul(power(X, 5, PREC), g, PREC), (h ^ g) >> x, PREC)
    yield "t_unit", PREC, t
    w = root(1 ^ (1 << 81), -81, PREC)
    yield "w_unit", PREC, w
    rest = div(t, power(w, 26, PREC), PREC)
    rho = root(descend(rest, w << 2), 13, 6 * HALF + 1)
    yield "rho", 6 * HALF + 1, rho
    one, three = residue(rho, 1), residue(rho, 3)
    yield "L1", 3 * HALF + 1, one
    yield "L3", 3 * HALF + 1, three
    assert one & -one == 1 << HALF
    n = 3 * HALF
    part = div(three, power(one >> HALF, 3, n), n)
    traced = sum(((part >> (n-13*i)) & 1) << i for i in range(1, 7))
    yield "poles", 7, traced


if __name__ == "__main__":
    writer = csv.writer(sys.stdout, lineterminator="\n")
    writer.writerow(("series", "bits", "hex"))
    for name, bits, polynomial in rows():
        writer.writerow((name, bits, format(polynomial, "x")))
