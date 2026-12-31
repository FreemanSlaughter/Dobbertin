#!/usr/bin/env python3
"""Check four-term progressions by independent field arithmetic and exact bounds."""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, gcd, isqrt
from pathlib import Path
import csv
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
HERE = Path(__file__).resolve().parent
LIMIT = 61


def rem(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def poly_gcd(x, y):
    while y:
        x, y = y, rem(x, y)
    return x


def multiply(x, y, f):
    z = 0
    while y:
        low = y & -y
        z ^= x << (low.bit_length() - 1)
        y ^= low
    return rem(z, f)


def power(x, e, f):
    y = 1
    for digit in bin(e)[2:]:
        y = multiply(y, y, f)
        if digit == '1':
            y = multiply(y, x, f)
    return y


def irreducible(n, p):
    f = (1 << n) + p
    z = 2
    for j in range(1, n + 1):
        z = multiply(z, z, f)
        if j < n and n % j == 0 and poly_gcd(z ^ 2, f) != 1:
            return False
    return z == 2


@cache
def tail(n):
    for p in range(3, 1 << n, 2):
        if p.bit_count() % 2 == 0 and irreducible(n, p):
            return p
    raise AssertionError(n)


def exponent(n, t):
    return sum(1 << ((j * t) % n) for j in range(4))


def small(n, t):
    f = (1 << n) + tail(n)
    d = exponent(n, t)
    values = set()
    for x in range(0, 1 << n, 2):
        y = power(x, d, f) ^ power(x + 1, d, f)
        if y in values:
            return False
        values.add(y)
    return True


def prime(n):
    return n > 1 and all(n % p for p in range(2, isqrt(n)+1))


def short(n, s):
    b = sum(1 << (j * s) for j in range(4)) - 3
    q = 1 << n
    return (q + 1 > 3*b and
            (q + 1 - 3*b)**2 > (b-1)**2 * (b-2)**2 * q)


@cache
def betti(ell, degrees):
    """Recheck every degree list in the raw and shifted Wan--Zhang formulas."""
    h = [1] + [0] * ell
    shifted = h.copy()
    degree = 1
    for d in degrees:
        degree *= d
        for j in range(1, ell + 1):
            h[j] += h[j - 1] * d
            shifted[j] += shifted[j - 1] * (d - 1)
    raw = 0
    for j in range(ell + 1):
        raw += degree * sum((-1)**i * comb(len(degrees) + j, i) * h[j - i]
                            for i in range(j + 1))
        if j:
            raw -= (-1)**j
    answer = ell % 2 + degree * sum(shifted[ell::-2])
    assert raw == answer
    return answer


@cache
def best(ell, s):
    """Only a sufficient test. A miss is always retained for further checking."""
    choices = []
    for m in range(3*s + 1):
        ds = [2] * (2 * m)
        for i in range(ell):
            ds.append(sum(1 << max(0, (i + j*s - m) // ell) for j in range(1, 4)))
        value = betti(ell, tuple(sorted(ds)))
        if m == 3*s:
            assert value - 3 < Fraction(200, 7)**ell * Fraction(1600, 289)**(3*s)
        choices.append(value)
    return min(choices)


def analytic(n, t):
    if short(n, t):
        return 'integer'
    for ell in range(2, n//6 + 1):
        s = min(ell*t % n, -ell*t % n)
        if not s or gcd(ell, s) != 1 or 2 * ell + 6 * s >= n:
            continue
        if 10 * ell + 15 * s < n:
            return 'coarse'
        if (best(ell, s) - 3)**2 < (1 << n):
            return 'exact'
    return None


def cases():
    # A prospective residue survives only if it survives all proper subfields.
    surviving = {3: set(), 5: {1, 2}, 7: {1, 2, 3}}
    for n in range(9, 301, 2):
        surviving[n] = set()
        subfields = [h for h in range(3, n, 2) if n % h == 0]
        for t in range(1, (n + 1)//2):
            if gcd(t, n) != 1:
                continue
            if any(min(t % h, -t % h) not in surviving[h] for h in subfields):
                continue
            method = analytic(n, t) or ('direct' if n <= LIMIT else 'open')
            if method == 'open':
                surviving[n].add(t)
            yield n, t, method


def even_moment(p, t):
    """Independent expansion of the Hermite power sum, truncating by degree."""
    mod = (1 << p) - 1

    def index(i):
        return 1 << ((i * t) % p)

    X, Y, Z = index(0), index(1), index(2)
    terms = [0, X, Z, 2*X, 2*Y, Y + Z, 3*X, X + 2*Y, 2*X + Z, X + Y + Z]
    for i in range(pow(t, -1, 2*p)):
        terms.extend((X + index(i), Z + index(i)))
    terms = [e for e, count in Counter(x % mod for x in terms).items() if count % 2]
    cubic = X + Y + Z
    assert [e for e in terms if e.bit_count() == 3] == [cubic]
    assert max(e.bit_count() for e in terms) == 3
    shifts = [index(i) for i in range(0, p, 3)]
    excess = len(shifts)*3 - p
    assert excess in (1, 2)
    # Relative to the all-cubic term, a changed factor may lose one
    # degree (a quadratic) or two degrees (a linear). Nothing else survives.
    target = (-cubic * sum(shifts)) % mod
    total = int(target == 0)
    quadratic = []
    for shift in shifts:
        row = {((e - cubic) * shift) % mod for e in terms if e.bit_count() == 2}
        total += int(target in row)
        if excess == 2:
            total += sum((e - cubic)*shift % mod == target for e in terms if e.bit_count() == 1)
            total += sum((target - a) % mod in old for old in quadratic for a in row)
        quadratic.append(row)
    return total % 2


def arithmetic():
    assert Fraction(200, 7)**2 < 2**10 and Fraction(1600, 289)**6 < 2**15
    assert 2 * 10 * 15 == 300
    for ell in range(6, 10):
        for s in range(1, 3*ell + 1):
            if gcd(ell, s) == 1:
                residues = {(1 + 3*j) * s % (3*ell) for j in range(ell)}
                assert any(2*ell < 3*min(r, 3*ell-r) < 3*ell for r in residues)
    for p in range(5, 84, 2):
        if p % 3:
            for t in range(1, p, 2):
                if gcd(t, p) == 1:
                    assert even_moment(p, t) == 1
    for n in range(4, 8):
        positive = [t for t in range(1, n) if small(n, t)]
        assert positive == (list(range(1, n)) if n in (5, 7) else [])


def main():
    arithmetic()
    data = list(cases())
    counts = Counter(method for n, t, method in data)
    assert counts == dict(direct=196, integer=664, exact=1029, coarse=2025, open=229)
    assert betti.cache_info().misses == 19503
    print(dict(counts), file=sys.stderr)
    direct = [(n, t, tail(n)) for n, t, m in data if m == 'direct']
    remaining = [(n, t) for n, t, m in data if m == 'open']
    assert all(prime(n) and 67 <= n <= 173 for n, t in remaining)
    if sys.argv[1:] == ['--tasks']:
        for task in direct:
            print(*task)
        return
    if sys.argv[1:] == ['--remaining']:
        print("n,t")
        for n, t in remaining:
            print(f"{n},{t}")
        return
    assert not sys.argv[1:]
    with (HERE / 'remaining.csv').open(newline='') as stream:
        reader = csv.reader(stream)
        assert next(reader) == ['n', 't']
        assert [tuple(map(int, row)) for row in reader] == remaining
    with (HERE / 'witnesses.csv').open(newline='') as stream:
        reader = csv.reader(stream)
        assert next(reader) == ['n', 't', 'tail', 'x', 'y']
        rows = list(reader)
    assert [tuple(map(int, r[:3])) for r in rows] == direct
    for (n, t, p), row in zip(direct, rows):
        x, y = map(lambda z: int(z, 16), row[3:])
        assert 0 <= x < (1 << n) and 0 <= y < (1 << n) and (x ^ y) > 1
        f = (1 << n) + p
        d = exponent(n, t)
        assert power(x, d, f) ^ power(x ^ 1, d, f) == power(y, d, f) ^ power(y ^ 1, d, f)
    print(f"Checked {len(rows)} witnesses and all bounds. Remaining cases: {len(remaining)}.")


if __name__ == '__main__':
    main()
