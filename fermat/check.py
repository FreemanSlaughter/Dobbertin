"""Verify the small case in the four-point argument.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import sys
from pathlib import Path
from math import gcd

if not __debug__:
    raise SystemExit("Use Python with assertions enabled")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "quadratic"))
from hunt import irreducible, verify


def power(x, d, n, low):
    def multiply(a, b):
        answer = 0
        for _ in range(n):
            if b & 1:
                answer ^= a
            b >>= 1
            a <<= 1
            if a >> n:
                a ^= 2**n + low
        return answer

    value = 1
    for bit in bin(d)[2:]:
        value = multiply(value, value)
        if bit == "1":
            value = multiply(value, x)
    return value


def certificate(q, t, rows):
    product = 1
    for n, low, d, x, y, value in rows:
        assert n % 2 and all(n % i for i in range(2, n))
        assert product % n
        irreducible(n, low)
        M = 2**n - 1
        assert d == (q + t * 2**((n+1)//2)) * pow(q, -1, M) % M
        assert gcd(d-1, M) == 1
        verify(n, low, d, x, y)
        for z in (x, y):
            assert power(z, d, n, low) ^ power(z ^ 1, d, n, low) == value
        product *= n
    bound = (q**4 + 2*(q*t)**2 - 1)//2
    assert product >= bound
    print(q, t, product, bound)


if __name__ == "__main__":
    certificate(3, 2, [(11, 5, 726, 58, 88, 1859), (13, 27, 5547, 236, 326, 6790)])
    certificate(3, -1, [(11, 5, 662, 20, 56, 61), (13, 27, 5419, 18, 120, 3444)])
    certificate(3, -2, [(11, 5, 1323, 40, 74, 188), (13, 27, 2646, 128, 190, 3638)])
