"""Check fixed-difference witnesses with binary polynomials. No search code needed."""

import csv
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent


def check(n, t, tail, x, y, b):
    assert n > 2 and all(n % j for j in range(2, isqrt(n) + 1))
    assert 0 < t < n and gcd(t, n) == 1
    assert 0 < tail < 2**n and 0 <= x < 2**n and 0 <= y < 2**n
    assert x ^ y == b and b > 1
    modulus = (1 << n) | tail

    def mul(a, c):
        r = 0
        while c:
            if c & 1:
                r ^= a
            a <<= 1
            c >>= 1
        while r.bit_length() > n:
            r ^= modulus << (r.bit_length() - n - 1)
        return r

    def power(a, e):
        r = 1
        for bit in bin(e)[2:]:
            r = mul(r, r)
            if bit == '1':
                r = mul(r, a)
        return r

    # Since n is prime, every factor of Z^(2^n)+Z has degree 1 or n.
    assert power(2, 2**n) == 2
    assert modulus % 2 and modulus.bit_count() % 2
    q = 2**t
    d = (1+q) * (1+q*q)

    def derivative(a):
        return power(a, d) ^ power(a ^ 1, d)

    value = derivative(x)
    assert value == derivative(y)
    # Also check the two trace conditions and the four lifts directly.
    def trace(a):
        v = a
        for _ in range(1, n):
            v = a ^ mul(v, v)
        return v

    z = mul(x, x) ^ x
    w = mul(z, z ^ mul(b, b) ^ b)
    for c in (b, b ^ 1):
        assert trace(mul(w, power(c, (1 << n)-3))) == 0
    weighted = 0
    for c in (0, 1, b, b ^ 1):
        shifted = x ^ c
        assert derivative(shifted) == value
        weighted ^= power(shifted, 1 + q)
    assert weighted == b ^ power(b, q)
    # Compare the explicit quadratic formula against direct evaluation.
    def conjugates(a):
        return [power(a, q**i) for i in range(4)]

    b0, b1, b2, b3 = vals = conjugates(b)
    v0, v1, v2 = b0 ^ b1, b1 ^ b2, b2 ^ b3
    inv = power(v1, (1 << n) - 2)
    for point in (x, 3, 19, (1 << n) - 1):
        x0, x1, x2, x3 = terms = conjugates(point)
        u0, u1, u2 = x0 ^ x1, x1 ^ x2, x2 ^ x3
        a = mul(v1, u0) ^ mul(v0, u1)
        c = mul(v2, u1) ^ mul(v1, u2)
        rhs = mul(inv, mul(a, c)) ^ derivative(0) ^ derivative(b)
        rhs ^= mul(mul(v2, 1 ^ mul(v0, inv)), mul(x1, x1))
        rhs ^= mul(mul(v0, 1 ^ mul(v2, inv)), mul(x2, x2))
        for i, xi in enumerate(terms):
            r = s = 1
            for j, bj in enumerate(vals):
                if j != i:
                    r, s = mul(r, bj), mul(s, bj ^ 1)
            rhs ^= mul(1 ^ r ^ s, xi)
        assert rhs == derivative(point) ^ derivative(point ^ b)
    print(f'n={n}, t={t}, b={b}, derivative=0x{value:x}')


def verify():
    jobs = [tuple(map(int, line.split())) for line in (HERE/'jobs').read_text().splitlines()]
    assert jobs and len({job[:2] for job in jobs}) == len(jobs)
    with (HERE/'witnesses.csv').open() as stream:
        rows = csv.reader(stream)
        assert next(rows) == ['n', 't', 'tail', 'x', 'y']
        for job, row in zip(jobs, rows, strict=True):
            n, t, tail = map(int, row[:3])
            assert (n, t) == job[:2]
            x, y = (int(s, 16) for s in row[3:])
            check(n, t, tail, x, y, job[2])
    check(79, 8, 29, 0x25c31b4aea338888f95b, 0x25c31b4aea33888bf95e, 196613)
    check(83, 8, 149, 0x4660348954239b13ed5c0, 0x4660348954239b13ed552, 146)
    print(f'{len(jobs)} distinct pairs and two extra collisions verified.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    verify()
