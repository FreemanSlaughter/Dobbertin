"""Verify the finite part of the cubic-denominator classification, Python 3.10+."""
from collections import Counter
import csv
from functools import lru_cache
from pathlib import Path

from indices import cases


def require(condition, data):
    if not condition:
        raise ValueError(data)


def rem(a, modulus):
    while a.bit_length() >= modulus.bit_length():
        a ^= modulus << (a.bit_length() - modulus.bit_length())
    return a


def gcd_poly(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def mul(a, b, modulus):
    result = 0
    while b:
        if b & 1:
            result ^= a
        a <<= 1
        b >>= 1
    return rem(result, modulus)


def square(a, modulus):
    # Insert a zero between consecutive bits and reduce modulo the field polynomial.
    return rem(int('0'.join(bin(a)[2:]), 2), modulus)


@lru_cache(maxsize=None)
def check_field(n, p):
    require(0 < p < 1 << n, (n, p))
    modulus = (1 << n) | p
    x = 2
    for j in range(1, n+1):
        x = square(x, modulus)
        if j < n and n % j == 0:
            require(gcd_poly(x ^ 2, modulus) == 1, (n, p, j))
    require(x == 2, (n, p))
    return modulus


def check_row(n, b, p, *xs):
    modulus = check_field(n, p)
    require(len(xs) == len(set(xs)) == 4, (n, b, xs))
    total = cubic = second = 0
    for x in xs:
        require(0 <= x < 1 << n, (n, b, x))
        total ^= x
        y = square(x, modulus)
        cubic ^= mul(x, y, modulus)
        for _ in range(1, b):
            y = square(y, modulus)
        second ^= mul(x, y, modulus)
    require((total, cubic, second) == (1, 0, 0), (n, b, xs))


def main():
    records = list(cases())
    print(Counter(kind for n, b, kind in records))
    needed = {(n, b) for n, b, kind in records if kind == 'witness'}
    count = len(needed)
    maximum = max(n for n, b in needed)
    with Path(__file__).with_name('witnesses.csv').open() as stream:
        rows = csv.reader(stream)
        require(next(rows) == ['n', 'b', 'p', 'x1', 'x2', 'x3', 'x4'], 'bad header')
        for row in rows:
            n, b, *data = map(int, row)
            require((n, b) in needed, (n, b, 'unexpected or duplicate row'))
            check_row(n, b, *data)
            needed.remove((n, b))
    require(not needed, sorted(needed))
    print(f'Checked {count} distinct witnesses. Largest degree {maximum}.')


if __name__ == '__main__':
    main()

