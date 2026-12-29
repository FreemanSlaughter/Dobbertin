#!/usr/bin/env python3
"""Regenerate first-prime jobs with --jobs or check the interval certificates."""
import csv
from collections import Counter
from math import gcd
from pathlib import Path
import sys

# The same polynomials are checked for irreducibility in verify.cpp.
TAILS = {23: 33, 29: 5, 37: 63}
B = 8


def jobs():
    # Reduced denominators. Brute-force the coefficient diamond.
    standard = [(1, 3)]
    for j in range(8):
        standard.extend([(1, 1 << j), (1 + (2 << (2*j)), -(1 << j))])
    for c in range(1, B+1, 2):
        for d in range(-(c//2), c//2+1):
            if c+abs(d) > B:
                continue
            for a in range(-B+1, B+1, 2):
                for b in range(-B+abs(a), B-abs(a)+1):
                    A, C = a*a-2*b*b, c*c-2*d*d
                    E, D = a*c-2*b*d, a*d-b*c
                    if not D or abs(A) < C or (abs(A) == C and E*D < 0):
                        continue
                    if gcd(A, C, E, D) != 1:
                        continue
                    if any((a,b) == (r*c+2*s*d,r*d+s*c) or
                           (c,d) == (r*a+2*s*b,r*b+s*a) for r,s in standard):
                        continue
                    h = max(abs(a)+abs(b), c+abs(d))
                    t = 3 + (h*h-1).bit_length()
                    n = next(p for p in range(4*t+1,8*t+1)
                             if all(p % i for i in range(2,p)))
                    M, rho = 2**n-1, 2**((n+1)//2)
                    assert gcd(a+b*rho, M) == gcd(c+d*rho, M) == 1
                    e = (a+b*rho)*pow(c+d*rho, -1, M) % M
                    yield n, TAILS[n], e


def verify(n, tail, e, x, y):
    def mul(a, b):
        r = 0
        while b:
            if b & 1:
                r ^= a
            a <<= 1
            b >>= 1
            if a >> n:
                a ^= 2**n + tail
        return r

    def power(a, j):
        b = 1
        while j:
            if j & 1:
                b = mul(a, b)
            a = mul(a, a)
            j >>= 1
        return b

    assert 2 <= x < 2**n and 2 <= y < 2**n and (x ^ y) > 1
    points = [x, x^1, y, y^1]
    a,b,c,d = (power(u, e) for u in points)
    assert (a ^ b ^ c ^ d) == 0
    assert len({power(u, e-1) for u in points}) > 1


def main():
    if not __debug__:
        raise SystemExit('Use Python with assertions enabled')
    tasks = sorted(jobs())
    if sys.argv[1:] == ['--jobs']:
        for row in tasks:
            print(*row)
        return
    with Path(__file__).with_name('interval.csv').open() as f:
        data = [tuple(map(int, row)) for row in csv.reader(f)]
    assert len(tasks) == len(data)
    for (n, tail, e), (nn, ee, x, y) in zip(tasks, data):
        assert (n, e) == (nn, ee)
        verify(n, tail, e, x, y)
    print(f'{len(tasks)} first-prime witnesses', dict(Counter(n for n, _, _ in tasks)))


if __name__ == '__main__':
    main()
