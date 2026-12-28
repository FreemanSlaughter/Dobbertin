#!/usr/bin/env python3
"""Check the finite certificates of shift-stable components with standard Python.

Run 'python3 verify.py' in any directory. This uses the exact family test from
templates/standard.py and does not run a collision search or use third-party code.
"""
from collections import Counter
from csv import reader
from functools import lru_cache
from itertools import product
from math import gcd
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "templates"))
from standard import Template

BOXES = [(2, 9, 18), (3, 2, 6), (4, 1, 4), (5, 1, 3)]


def rows(path):
    with (HERE / path).open() as data:
        for row in reader(data):
            yield tuple(map(int, row))


def pgcd(a, b):
    """Polynomial gcd over F2."""
    while b:
        while a.bit_length() >= b.bit_length():
            a ^= b << (a.bit_length() - b.bit_length())
        a, b = b, a
    return a


def pmul(x, y, mod):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        y >>= 1
    while z.bit_length() >= mod.bit_length():
        z ^= mod << (z.bit_length() - mod.bit_length())
    return z


def ppow(x, d, mod):
    z = 1
    while d:
        if d & 1:
            z = pmul(x, z, mod)
        d >>= 1
        if d:
            x = pmul(x, x, mod)
    return z


def field(n, tail):
    assert 0 < tail < (1 << n) and n >= 3
    mod = (1 << n) | tail
    x = 2
    for j in range(1, n + 1):
        x = pmul(x, x, mod)
        if j < n and n % j == 0:
            assert pgcd(x ^ 2, mod) == 1
    assert x == 2
    return mod


def prime_base(n):
    assert n > 1 and n % 2 == 1
    p = next(i for i in range(2, n + 1) if n % i == 0)
    while n % p == 0:
        n //= p
    assert n == 1
    return p


def witness(n, d, x, y, mod):
    assert 1 <= d < 1 << n and 2 <= x < 1 << n and 2 <= y < 1 << n
    assert x ^ y >= 2
    a, b, c, e = (ppow(z, d, mod) for z in (x, x ^ 1, y, y ^ 1))
    assert a ^ b ^ c ^ e == 0
    assert pmul(a, x ^ 1, mod) != pmul(b, x, mod) or pmul(a, y, mod) != pmul(c, x, mod)


def det(M):
    if not M:
        return 1
    return sum((-1)**j * a * det([r[:j] + r[j + 1:] for r in M[1:]])
               for j, a in enumerate(M[0]) if a)


def degree_bound(p, q, A):
    k = 1
    for u in (p, q):
        for _ in range(len(u)):
            v = [sum(x*y for x, y in zip(u, col)) for col in zip(*A)]
            k *= sum(map(abs, v)) + max(0, -sum(v))
            u = (2*u[-1],) + u[:-1]
    return k


@lru_cache(None)
def specialize(p, n):
    e = pow(len(p), -1, n)
    return sum(a << ((i*e) % n) for i, a in enumerate(p)) % ((1 << n) - 1)


def covers(ell, p, q, K, primes, witnesses):
    used = 1
    for n, r in sorted(primes.items()):
        if ell % r == 0 or used % r == 0:
            continue
        a, b = specialize(p, n), specialize(q, n)
        M = (1 << n) - 1
        if gcd(b, M) != 1:
            a, b = b, a
        if gcd(b, M) != 1:
            continue
        d = (a * pow(b, -1, M)) % M or M
        if (n, d) in witnesses:
            used *= r
            if 4*used > K*K:
                return n
    raise AssertionError((ell, p, q, K, used))


def universe():
    for ell, b, cap in BOXES:
        polys = [(x,) + t for x in range(1, b + 1, 2)
                 for t in product(range(-b, b + 1), repeat=ell - 1)
                 if x + sum(map(abs, t)) <= cap]
        for p in polys:
            for h in polys:
                if h > p:
                    continue
                for s in ((1, -1) if h != p else (-1,)):
                    q = tuple(s*a for a in h)
                    yield ell, p, q


def main():
    if not __debug__:
        raise SystemExit("Re-run Python without -O.")
    fields = {}
    with (HERE / "moduli.txt").open() as f:
        for line in f:
            n, t = map(int, line.split())
            assert n not in fields
            fields[n] = field(n, t)
    primes = {n: prime_base(n) for n in fields}
    witnesses = set()
    for n, d, x, y in rows("witnesses.csv"):
        assert (n, d) not in witnesses
        witness(n, d, x, y, fields[n])
        witnesses.add((n, d))
    print(f"Checked {len(witnesses)} witnesses.")
    cases = {}
    for ell, *entries in rows("cases.csv"):
        assert len(entries) == 2*ell + 1 + ell**2
        p, q = tuple(entries[:ell]), tuple(entries[ell:2*ell])
        K, *data = entries[2*ell:]
        A = [data[i:i + ell] for i in range(0, len(data), ell)]
        assert abs(det(A)) == 1
        assert K == degree_bound(p, q, A)
        key = (ell, p, q)
        assert key not in cases
        cases[key] = K
    standard = Counter()
    certified = Counter()
    maximum = Counter()
    for ell, p, q in universe():
        if Template(ell, p, q).matches:
            standard[ell] += 1
        else:
            K = cases.pop((ell, p, q))
            n = covers(ell, p, q, K, primes, witnesses)
            maximum[ell] = max(maximum[ell], n)
            certified[ell] += 1
    assert not cases
    for ell, b, cap in BOXES:
        print(f"ell={ell} b={b} H<={cap}  standard={standard[ell]} "
              f"certified={certified[ell]} max_n={maximum[ell]}")
    print(f"Certified {sum(certified.values())} representatives.")


if __name__ == "__main__":
    main()
