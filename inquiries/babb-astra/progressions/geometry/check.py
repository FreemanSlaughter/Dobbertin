#!/usr/bin/env python3
"""Verify the 125 bounds by direct truncated polynomial multiplication."""
from collections import defaultdict
from csv import reader
from functools import cache
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def records(name, header):
    with (HERE / name).open(newline="") as stream:
        rows = reader(stream)
        assert next(rows) == header.split(",")
        return [tuple(map(int, row)) for row in rows]


def times_linear(polynomial, row):
    result = defaultdict(int)
    for monomial, coefficient in polynomial.items():
        for unit, scale in row.items():
            if monomial & (2 * unit) == 0:
                result[monomial + unit] += coefficient * scale
    return result


def finish(polynomial, j, affine):
    """Extract h_j² after multiplying by 1−h_j, or by h_j."""
    reduced = defaultdict(int)
    shift = 2 * j
    for monomial, coefficient in polynomial.items():
        power = (monomial >> shift) & 3
        if power == 1:
            reduced[monomial ^ (1 << shift)] += -coefficient if affine else coefficient
        if power == 2 and affine:
            reduced[monomial ^ (2 << shift)] += coefficient
    return {m: c for m, c in reduced.items() if c}


@cache
def direct(length, step, affine):
    # Encode each exponent in two bits. No transfer matrices are used.
    rows = []
    for i in range(length):
        row = defaultdict(int)
        for j in range(i, i + 4):
            row[1 << (2 * (j % length))] += 1 << (j * step // length - i * step // length)
        rows.append(row)
    last_use = [max(i for i, row in enumerate(rows) if 1 << (2 * j) in row)
                for j in range(length)]
    polynomial = {0: 1}
    for i, row in enumerate(rows):
        term = times_linear(polynomial, row)
        product = defaultdict(int)
        while term:
            for m, c in term.items():
                product[m] += c
            if not affine:
                break
            term = times_linear(term, row)
        polynomial = product
        # Keep each variable only while some later row still uses it.
        for j, last in enumerate(last_use):
            if last == i:
                polynomial = finish(polynomial, j, affine)
    assert set(polynomial) == {0}
    return polynomial[0]


def main():
    source = records("remaining.csv", "n,t")
    assert len(set(source)) == len(source) == 229
    certificates = records("flags.csv", "n,t,ell,s,bound")
    solved = set()
    for n, t, length, step, estimate in certificates:
        assert (n, t) in source and (n, t) not in solved
        assert all(n % p for p in range(2, isqrt(n) + 1))
        assert 2 <= length < n and 0 < step < n and gcd(length, step) == 1
        assert step in (length * t % n, -length * t % n)
        a = direct(length, step, True)
        b = direct(length, step, False)
        assert a >= 0 and b > 0 and 4 <= estimate == a + 2 * b
        q = 1 << n
        assert q * (estimate - 4)**2 < (q - 1)**2
        solved.add((n, t))
    assert len(solved) == 125
    print(f"Checked {len(solved)} exclusions by direct polynomial multiplication.")


if __name__ == "__main__":
    main()
