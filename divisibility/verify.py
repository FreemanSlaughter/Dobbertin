"""Certificate checks for collision data, with no dependence on the search.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from pathlib import Path
import csv


def mod(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def pgcd(a, b):
    while b:
        a, b = b, mod(a, b)
    return a


def mul(a, b, f):
    c = 0
    while b:
        if b & 1:
            c ^= a
        a <<= 1
        b >>= 1
    return mod(c, f)


def power(x, d, f):
    z = 1
    for b in bin(d)[2:]:
        z = mul(z, z, f)
        if b == '1':
            z = mul(z, x, f)
    return z


def irreducible(n, f):
    assert f.bit_length() == n + 1
    x = 2
    for i in range(1, n + 1):
        x = mul(x, x, f)
        if i <= n // 2:
            assert pgcd(x ^ 2, f) == 1
    assert x == 2


def prime(n):
    return n >= 2 and all(n % d for d in range(2, n))


def main():
    bound = 5 + 3**30 * 6**8 * 26**8
    assert (bound * bound).bit_length() == 212
    expected = {n for n in range(11, 212, 2) if prime(n)} | {25, 35, 49}
    seen = set()
    with Path(__file__).with_name("quartic.csv").open() as handle:
        for row in csv.reader(handle):
            n = int(row[0])
            assert n in expected and n not in seen
            seen.add(n)
            t, x, y = (int(a, 16) for a in row[1:])
            assert all(0 < a < 1 << n for a in (t, x, y))
            assert not {1, 0}.intersection({x, y, x ^ y})
            f = (1 << n) + t
            irreducible(n, f)
            m = (1 << n) - 1
            r = 1 << pow(4, -1, n)
            d = (1 + r**2 - r**3) % m
            assert gcd(d, m) == gcd(d - 1, m) == 1
            assert power(x, d, f) ^ power(x ^ 1, d, f) == power(y, d, f) ^ power(y ^ 1, d, f)
    assert seen == expected
    assert {11, 13, 17, 19} <= seen and 11 * 13 * 17 * 19 > (300 // 2)**2
    assert all(any(n % a == 0 for a in seen | {3}) for n in range(9, 212, 2))
    print(f"Verified {len(seen)} collisions. Subfield coverage through 211. B^2 < 2^212.")


if __name__ == "__main__":
    main()
