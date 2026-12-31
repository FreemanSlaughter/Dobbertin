#!/usr/bin/env python3
"""Verify complete finite fibers and arithmetic signs without resultants.

Use five binary bits per coefficient in F_32[z], modulo u^5+u^2+1.
All matrix operations use exact field arithmetic.
"""
from pathlib import Path
from csv import DictReader
from math import comb, gcd

if not __debug__:
    raise SystemExit("Run without -O: the checks use assertions.")

ROOT = Path(__file__).resolve().parent
DIGITS = "0123456789abcdefghijklmnopqrstuv"


def decode(s):
    return sum(DIGITS.index(c) << (5*i) for i, c in enumerate(s))


def gf(x, y):
    v = 0
    while y:
        if y & 1:
            v ^= x
        x <<= 1
        if x >= 32:
            x ^= 37
        y >>= 1
    return v


def fpow(x, d):
    v = 1
    for _ in range(d):
        v = gf(v, x)
    return v


TABLE = [[gf(x, y) for y in range(32)] for x in range(32)]
INVERSE = [0]+[r.index(1) for r in TABLE[1:]]


def degree(v):
    return (v.bit_length()-1)//5


def head(v):
    return v >> (5*degree(v))


class Quotient:
    def __init__(self, h):
        self.n = degree(h)
        assert head(h) == 1
        self.h = h
        self.top = (self.n-1)*5
        self.first = ((1 << (5*self.n+5))-1)//31
        self.reduce = self.all(h)
        odd_digits = 31*((1 << (10*((self.n+1)//2)))-1)//1023
        self.unit((h >> 5) & odd_digits)

    def times_u(self, a):
        high = (a >> 4) & self.first
        return ((a ^ (high << 4)) << 1) ^ (high * 5)

    def scale(self, a, v):
        out = 0
        while v:
            if v & 1:
                out ^= a
            v >>= 1
            if v:
                a = self.times_u(a)
        return out

    def all(self, a):
        out = [0]
        for _ in range(5):
            out.extend([b ^ a for b in out])
            a = self.times_u(a)
        return out

    def unit(self, a):
        # Euclidean gcd against the defining polynomial.
        x = self.h
        while degree(a) > 0:
            c = INVERSE[head(a)]
            while degree(x) >= degree(a):
                d = degree(x)-degree(a)
                x ^= self.scale(a, TABLE[c][head(x)]) << (5*d)
            x, a = a, x
        assert a

    def times_z(self, x):
        return (x << 5) ^ self.reduce[x >> self.top]

    def mul(self, x, y):
        if x.bit_length() < y.bit_length():
            x, y = y, x
        if y < 32:
            return self.scale(x, y)
        vals = self.all(x)
        r = 0
        for i in range(degree(y)*5, -1, -5):
            r = self.times_z(r) ^ vals[(y >> i) & 31]
        return r

    def power(self, x, d):
        if d == 0:
            return 1
        r = x
        for t in bin(d)[3:]:
            r = self.mul(r, r)
            if t == "1":
                r = self.mul(r, x)
        return r

    def pair(self, x, y):
        # Adjoin X satisfying X^2+X=z. Return the product on (1,X).
        a, b = x
        c, d = y
        s = self.mul(a, c)
        return s ^ self.times_z(self.mul(b, d)), s ^ self.mul(a ^ b, c ^ d)

    def pair_pow(self, x, d):
        r = x
        for t in bin(d)[3:]:
            r = self.pair(r, r)
            if t == "1":
                r = self.pair(r, x)
        return r

    def trace(self, x, y):
        # Tr(x * conjugate(y)).
        return self.mul(x[0], y[1]) ^ self.mul(x[1], y[0])

    def norm(self, x):
        a, b = x
        return self.mul(a, a ^ b) ^ self.times_z(self.mul(b, b))

    def rank(self, right):
        # On the roots of H the map pi is defined by
        # pi(z)=z^32, or pi(z)^4=right(z) for the four-slot case.
        basis = {}
        src = dst = 1
        for _ in range(self.n):
            v = src ^ dst
            while v:
                k = degree(v)
                if k not in basis:
                    scales = self.all(self.scale(v, INVERSE[head(v)]))
                    # Two shorter tables reduce peak memory.
                    basis[k] = scales[:8], scales[::8]
                    break
                m = head(v)
                lo, hi = basis[k]
                v ^= lo[m & 7] ^ hi[m >> 3]
            if right is None:
                src = self.times_z(src)
                for _ in range(32):
                    dst = self.times_z(dst)
            else:
                for _ in range(4):
                    src = self.times_z(src)
                dst = self.mul(right, dst)
        return len(basis)


def size(A, B, ell, q, rev):
    if rev:
        d = ((2**ell-2)*B**ell + 2*max(0, B**ell-q*A**ell)
             + max(0, q*A**ell-(B+1)**ell))
    else:
        d = (q*(2**ell-2)*B**ell+2*max(0, q*B**ell-A**ell)
             + sum(comb(ell, j)*max(0, (A-1)**j-q*B**j)
                   for j in range(1, ell+1)))
    assert not d % 2
    return d//2


def prediction(A, B, ell, q, rev):
    eps = int(q == 4)
    if rev:
        R = q*A**ell > B**ell
        chi = B % 8 in (3, 5)
        result = eps+(chi+eps+ell-1)*R+eps*(q*A**ell > (B+1)**ell)
    else:
        T = q*B**ell > A**ell
        chi = A % 8 in (3, 5)
        result = eps+(chi+eps)*T+chi*(A-1 > q*B)
        for j in range(1, ell+1):
            if (A-1)**j > q*B**j:
                result += eps*comb(ell, j)*(j+(ell-j)*(B % 4 == 3))
    return result % 2


def ordinary(A, B, ell, q, rev):
    # Require the easy range of mixed-block-letters Theorem 1.
    assert (B+1 if rev else A-1) % 4 == 0
    assert rev or abs(A-1-q*B) != 4
    if q == 4:
        C, D = (B+1, A) if rev else (A-1, B)
        for j in ([ell-1] if rev else range(1, ell)):
            assert C <= D or C**j >= 4*D**j or abs(4*D**(j+1)-C**(j+1)) > 4*D**j


def check(row):
    assert row["order"] in ("forward", "reverse")
    rev = row["order"] == "reverse"
    A, B, ell, u = (int(row[t]) for t in ("A", "B", "ell", "u"))
    q = 1 << u
    n = size(A, B, ell, q, rev)
    assert ell in (3, 4) and gcd(u, ell) == 1 and u >= 2
    assert A >= 3 and B >= 3 and A & B & 1
    ordinary(A, B, ell, q, rev)
    c = [DIGITS.index(ch) for ch in row["target"]]
    assert len(c) == ell and len(row["H"]) == n+1
    R = Quotient(decode(row["H"]))
    assert R.n == n
    slots = [(0, 1)]
    for j in range(1, 4):
        series = row["X"+str(j)]
        if j < ell:
            assert len(series) == n
            slots.append((decode(series), 1))
        else:
            assert not series
    slots.append(R.pair_pow(slots[0], q))
    for i in range(ell):
        x, y = slots[i:i+2]
        R.unit(R.norm(x))
        t, w = (y, x) if rev else (x, y)
        p, r = R.pair_pow(t, A), R.pair_pow(w, B)
        assert R.trace(p, r) == R.scale(R.norm(r), c[i])
        # Diagonal derivative of the original rational row.
        jac = R.trace(p, R.pair(w, r)) if rev else R.trace(R.pair_pow(t, A-1), r)
        R.unit(jac)
    if ell == 3:
        rank = R.rank(None)
    else:
        assert u == 3
        assert [fpow(x, 4) for x in c] == c[1:]+[fpow(c[0], q)]
        rank = R.rank(R.norm(slots[1]))
    sign = prediction(A, B, ell, q, rev)
    print(row["order"], A, B, ell, u, "N", n, "rank", rank, "predicted", sign, flush=True)
    assert rank % 2 == sign
    return n, rank


def main():
    expected = [
        ("reverse", 3, 3, 3, 2, "2bi", 103, 96),
        ("reverse", 3, 3, 3, 4, "2bi", 265, 259),
        ("forward", 5, 3, 3, 2, "2bi", 324, 317),
        ("forward", 13, 3, 3, 2, "3ck", 1296, 1287),
        ("reverse", 3, 3, 4, 3, "2gr4", 763, 758),
        ("reverse", 3, 7, 3, 2, "4dm", 1264, 1261),
        ("forward", 5, 3, 3, 4, "2bi", 1603, 1593),
        ("forward", 13, 5, 3, 2, "2bi", 2180, 2172),
        ("forward", 21, 3, 3, 2, "3ck", 4828, 4821),
        ("forward", 25, 3, 3, 2, "2bi", 8010, 8000),
    ]
    with (ROOT / "fibers.csv").open(encoding="ascii", newline="") as fp:
        rows = list(DictReader(fp))
    assert len(rows) == len(expected)
    for row, info in zip(rows, expected):
        assert list(row.values())[:6] == list(map(str, info[:6]))
        assert check(row) == info[6:]
    print("All ten fibers passed,", sum(r[6] for r in expected), "letters.")


if __name__ == "__main__":
    main()
