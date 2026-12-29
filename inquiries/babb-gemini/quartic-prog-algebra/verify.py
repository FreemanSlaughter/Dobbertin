#!/usr/bin/env python3
"""Verify direct APN counterexamples without using the polynomial search."""
import csv
import math
from collections import Counter
from pathlib import Path

if not __debug__:
    raise SystemExit("Run Python with assertions enabled.")

CASES = {
    (79, 8), (79, 9), (79, 30), (79, 33), (79, 36), (83, 7),
    (83, 15), (89, 8), (89, 16), (89, 37), (97, 15),
}


def remainder(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def gcd(a, b):
    while b:
        a, b = b, remainder(a, b)
    return a


def primes(n):
    for i in range(2, n + 1):
        if n % i == 0:
            yield i
            while n % i == 0:
                n //= i


class Field:
    def __init__(self, n, tail):
        self.n = n
        assert 0 < tail < (1 << n) and tail % 2
        self.f = (1 << n) | tail
        x = 2
        check = {n // r for r in primes(n)}
        for i in range(1, n + 1):
            x = self.mul(x, x)
            if i in check:
                assert gcd(x ^ 2, self.f) == 1
        assert x == 2

    def mul(self, a, b):
        result = 0
        while b:
            bit = b & -b
            result ^= a * bit
            b ^= bit
        return remainder(result, self.f)

    def power(self, x, exponent):
        result = 1
        for bit in bin(exponent)[2:]:
            result = self.mul(result, result)
            if bit == '1':
                result = self.mul(result, x)
        return result

    def trace(self, v):
        result = 0
        for _ in range(self.n):
            result ^= v
            v = self.mul(v, v)
        assert result in (0, 1)
        return result


def direct():
    path = Path(__file__).with_name('witnesses.csv')
    seen = set()
    with path.open(newline='', encoding='ascii') as src:
        data = csv.reader(src)
        assert next(data) == ['n', 't', 'ell', 's', 'tail', 'z', 'x', 'y']
        for row in data:
            n, t, ell, s, tail, z = map(int, row[:6])
            x, y = (int(h, 16) for h in row[6:])
            assert (n, t) in CASES and (n, t) not in seen
            seen.add((n, t))
            assert 0 < 2*t < n and math.gcd(n, t) == math.gcd(n, ell) == 1
            assert ell > 0 and s > 0 and (ell*t) % n in {s % n, -s % n}
            assert 0 <= x < (1 << n) and 0 <= y < (1 << n)
            assert x ^ y == z and z > 1
            sites = {j*t % n for j in range(4)}
            assert len(sites) == 4
            exponent = sum(1 << j for j in sites)
            K = Field(n, tail)
            left = K.power(x, exponent) ^ K.power(x ^ 1, exponent)
            right = K.power(y, exponent) ^ K.power(y ^ 1, exponent)
            assert left == right
    assert seen == CASES
    print(f"{len(seen)} direct derivative collisions in degrees {sorted({n for n, t in seen})}")


def trace_checks():
    # Compare the image of H, the two trace equations and the mixed
    # quadratic identity by direct evaluation in small even and odd fields.
    count = 0
    for n, tail in [(4, 3), (5, 5), (6, 3), (7, 3), (8, 29)]:
        K = Field(n, tail)
        q = 1 << n
        mul = K.mul
        for ell in range(1, n):
            if math.gcd(ell, n) != 1:
                continue
            e = pow(ell, -1, n)
            rho = [K.power(x, 1 << e) for x in range(q)]
            for z in (2, 3, 5):
                r = z ^ rho[z]
                c = K.power(mul(r, rho[r]), q - 2)
                out = Counter()
                for x in range(q):
                    u = mul(rho[r], x ^ rho[x]) ^ mul(r, rho[x] ^ rho[rho[x]])
                    out[u] += 1
                keep = {u for u in range(q) if K.trace(mul(c, u)) == 0
                        and K.trace(mul(rho[z], mul(c, u))) == 0}
                assert out == Counter({u: 4 for u in keep})
                for s in (1, n - 1):
                    t = e*s % n
                    idx = [1 << (j*t % n) for j in range(4)]
                    Z = [K.power(z, i) for i in idx]
                    l0, l1, l2 = Z[1] ^ Z[2], Z[0] ^ Z[2], Z[0] ^ Z[1]
                    exponent = sum(idx)

                    def Q(x):
                        return (K.power(x, exponent) ^ K.power(x ^ 1, exponent)
                                ^ K.power(x ^ z, exponent) ^ K.power(x ^ z ^ 1, exponent))

                    constant = Q(0)
                    for x in range(q):
                        X = [K.power(x, i) for i in idx]
                        L = mul(X[0], l0) ^ mul(X[1], l1) ^ mul(X[2], l2)
                        mixed = mul(L, K.power(L, idx[1]))
                        mixed ^= mul(mul(l1, K.power(l0, idx[1])), mul(X[1], X[1]))
                        mixed ^= mul(mul(l2, K.power(l1, idx[1])), mul(X[2], X[2]))
                        linear = 0
                        for i, xi in enumerate(X):
                            a, b, d = Z[:i] + Z[i+1:]
                            coeff = a ^ b ^ d ^ mul(a, b) ^ mul(a, d) ^ mul(b, d)
                            linear ^= mul(xi, coeff)
                        assert mixed == mul(l0, Q(x) ^ constant ^ linear)
                        count += 1
    print(f"{count:,} small-field identity checks, with all trace fibers checked")


if __name__ == '__main__':
    direct()
    trace_checks()
