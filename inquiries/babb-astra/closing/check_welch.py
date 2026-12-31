"""Check the two explicit cubics in welch.md and single-runs.md.

The tests use the cut-chain polynomial directly, without estimating
geometric component counts from the number of specialized linear factors.
"""
from collections import Counter
from itertools import product
from random import Random

from closing import closing_poly
from gf2poly import Field


def check_welch(n):
    F = Field(n)
    mul, div = F.mul, F.div

    def sq(z):
        return mul(z, z)

    def h(z):
        return sq(z) ^ z ^ 1

    def row(z, u):
        return mul(F.pw(z, 3), u) ^ mul(F.pw(z ^ 1, 3), u ^ 1)

    def linear(s, t, x):
        a, b = h(s), h(t)
        r, p = a ^ b, mul(a, b)
        w = sq(r) ^ p
        return mul(mul(r, w), mul(sq(a), x ^ sq(s))) == mul(sq(p), r ^ w)

    counts = Counter()
    for s, t in product(range(F.q), repeat=2):
        a, b = h(s), h(t)
        r, p = a ^ b, mul(a, b)
        if not p or not r:
            continue
        w = sq(r) ^ p
        u, v = div(r, p), div(sq(r), p)
        c = div(mul(r, w), F.pw(p, 3))
        # The original routine intentionally excludes binary s or t.
        poly = closing_poly(F, 3, -1, 2, s, t, [])
        for x in range(F.q):
            L = mul(sq(a), x ^ sq(s))
            y = sq(t) ^ div(L, sq(b))
            assert row(sq(s), x) == row(sq(t), y)
            C = row(x, s) ^ row(y, t)
            if s > 1 and t > 1:
                assert poly is not None and F.peval(poly, x) == C
            Z = mul(c, L)
            f = Z ^ 1 ^ u ^ v
            g = sq(Z) ^ mul(u ^ v, Z) ^ mul(v, v ^ 1)
            assert mul(c, C) == mul(f, g)
            assert C == (mul(sq(c), F.pw(L, 3)) ^ mul(c, sq(L))
                         ^ mul(sq(u) ^ u, L) ^ mul(r, w ^ r))
            counts["evaluations"] += 1
            if C or not h(x) or not h(y) or h(x) == h(y):
                continue
            assert (f == 0) != (g == 0)
            assert linear(s, t, x) == (f == 0)
            assert linear(x, y, sq(s)) != linear(s, t, x)
            counts["linear" if not f else "quadratic"] += 1
    assert counts["linear"] == counts["quadratic"] > 0
    print(f"Welch over GF(2^{n}): {dict(counts)}")


def check_single_runs():
    F = Field(11)
    mul, div = F.mul, F.div
    rng = Random(523)

    def sq(z):
        return mul(z, z)

    def H(z):
        return sq(z) ^ z

    tests = 0
    for ell, j in product(range(2, 8), (-5, -3, -2, -1, 1, 2, 3, 5)):
        count = 0
        for _ in range(100):
            if count == 20:
                break
            s, t = rng.sample(range(2, F.q), 2)
            x, y = (F.pw(z, 1 << max(-j, 0)) for z in (s, t))
            u, v = (F.pw(z, 1 << max(j, 0)) for z in (s, t))
            mids = []
            for _ in range(ell-2):
                T = rng.randrange(2, F.q)
                x, y = x ^ mul(T, H(x)), y ^ mul(T, H(y))
                mids.append(x)
            A, B = H(x), H(y)
            C = closing_poly(F, -1, j, ell, s, t, mids)
            if not C or not A or not B or A == B:
                continue
            U, V = x ^ u, y ^ v
            c0 = mul(B, U) ^ mul(A, V)
            c2 = mul(sq(B), U) ^ mul(sq(A), V)
            c3 = mul(mul(A, B), A ^ B)
            assert F.pcompose_affine(C, A, x) == [c0, c0, c2, c3]
            if ell == 2 and j == 1:
                assert c0 == 0 and c2 == c3
            if ell == 2 and j == 2:
                assert c0 == c2 == c3
            if ell == 3 and j in (1, 2):
                a, b = H(s), H(t)
                rho = div(1 ^ T, sq(T))
                lam = 0 if j == 1 else F.inv(sq(T))
                mu = (T ^ 1) if j == 1 else div(F.pw(T ^ 1, 3), sq(T))
                L = mul(mul(a ^ rho, b ^ rho), a ^ b ^ rho)
                assert c0 == mul(mul(mu, sq(T)), mul(mul(a, b), a ^ b))
                assert div(c3, c0) == div(mul(sq(sq(T)), L), mu)
                assert div(c2, c0) == (mul(lam, div(c3, c0))
                                       ^ mul(sq(T), sq(a) ^ mul(a, b) ^ sq(b) ^ sq(rho)))
            count += 1
        assert count == 20, (ell, j)
        tests += count
    print("Single-run cubic coefficient comparisons:", tests)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_welch(5)
    check_welch(6)
    check_single_runs()
