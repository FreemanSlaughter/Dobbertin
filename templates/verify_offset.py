"""Direct check of the example m = 13, ell = 2, independent of the search."""
import csv
from pathlib import Path


def rem(a, f):
    while a.bit_length() >= f.bit_length():
        a ^= f << (a.bit_length() - f.bit_length())
    return a


def binary_gcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def multiply(a, b, f):
    v = 0
    while b:
        if b & 1:
            v ^= a
        a <<= 1
        b >>= 1
    return rem(v, f)


def field(n, tail):
    assert 0 < tail < 1 << n
    f = (1 << n) + tail
    x = 2
    for j in range(1, n+1):
        x = multiply(x, x, f)
        if j < n and n % j == 0:
            assert binary_gcd(x ^ 2, f) == 1
    assert x == 2
    return f


def power(x, d, f):
    r = 1
    for bit in bin(d)[2:]:
        r = multiply(r, r, f)
        if bit == "1":
            r = multiply(r, x, f)
    return r


def derivative(x, d, f):
    return power(x, d, f) ^ power(x ^ 1, d, f)


def exponent(n):
    return 13 + (1 << ((n+1)//2))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use Python with assertions enabled")
    ell, s, H = 2, 1, 14
    A = 2*H+7
    B = ell+1 + 3**(6*s+3*ell) * (2*H)**(2*ell) * (2*A)**(2*ell)
    threshold = max(2, ell, (B*B).bit_length())
    assert threshold == 126
    for n, tail in [(3, 3), (5, 5), (7, 3)]:
        f = field(n, tail)
        values = {derivative(x, exponent(n), f) for x in range(0, 1 << n, 2)}
        assert len(values) == 1 << (n-1)
    with Path(__file__).with_name("offset13.csv").open() as stream:
        rows = [tuple(map(int, row)) for row in csv.reader(stream)]
    assert [r[0] for r in rows] == list(range(9, threshold, 2))
    for n, tail, x, y in rows:
        f = field(n, tail)
        assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
        d = exponent(n)
        assert derivative(x, d, f) == derivative(y, d, f), n
    print(f"Threshold {threshold}. Three APN cases and {len(rows)} collisions verified.")

