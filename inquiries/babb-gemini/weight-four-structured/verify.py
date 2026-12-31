"""Independent arithmetic, coverage, and finite-field checks for product.tex."""

from collections import Counter
import csv
from fractions import Fraction
from functools import cache
from math import comb, gcd
from pathlib import Path

import bridge

if not __debug__:
    raise RuntimeError("Please run with assertions enabled, without -O.")


def threshold_checks():
    x = Fraction(1, 10)
    a = 5 / (x * (1 - 4 * x))
    b = (2 / (1 - x)) ** 2
    assert a == Fraction(250, 3) and b == Fraction(400, 81)
    assert (a + 1) ** 2 < 2**13 and b * b < 2**5
    # Diamond 13|u|+5|v|<n, covolume n.
    assert Fraction(2 * 130**2, 13 * 5) == 4 * 130
    assert Fraction(2 * 131**2, 13 * 5) > 4 * 131
    # Composite estimates with e=h and e=p respectively.
    assert 13 + 5 == 18
    assert 17 - 5 > (13 + 5) // 2
    assert 18 * 13**2 == 3042


@cache
def betti(ell, s):
    # [x^i] (1-4x)^(-ell) (1-x)^(-2s) by binomial convolution.
    first = [comb(ell + j - 1, j) * 4**j for j in range(ell + 1)]
    second = [comb(2 * s + j - 1, j) for j in range(ell + 1)] if s else [1] + [0] * ell
    h = [sum(first[j] * second[i - j] for j in range(i + 1)) for i in range(ell + 1)]
    # Independently expand one defining equation at a time.
    check = [1] + [0] * ell
    for d in [5] * ell + [2] * (2 * s):
        for i in range(1, ell + 1):
            check[i] += (d - 1) * check[i - 1]
    assert check == h
    prod = 5**ell * 4**s
    result = prod * sum(h[ell % 2 :: 2]) + (ell & 1)
    assert result == sum(
        prod * sum((-1) ** (j - i) * h[i] for i in range(j + 1)) - (j != 0) * (-1) ** j
        for j in range(ell + 1)
    )
    assert result**2 < 1 << (13 * ell + 5 * s)
    return result


def positive(n, t):
    """Only used for odd subfields and for the small direct check."""
    t = min(t % n, -t % n)
    return t == 0 or (t == 1 and n % 3 != 0) or n in (5, 7) or (n == 9 and t == 3)


def classify(n, t):
    a = 3 * ((1 << t) + 1)
    d = a - 3
    g0 = 2 + d * d - 3 * d
    assert a > 3 and a % 4 == 3 and g0 == (a - 4) * (a - 5)
    q = 1 << n
    v = q + 1 - 3 * d
    if v > 0 and v * v > g0 * g0 * q:
        return "short"
    for ell in range(2, min(20, n) + 1):
        s, b = min(((ell * b) % n, b) for b in (t, -t))
        k = (ell * b - s) // n
        g = gcd(ell, s)
        if gcd(g, k) != 1 or (ell == 2 and s == 0):
            continue
        assert not n % g and ell * b == s + k * n
        assert ell != 4 or s % 2
        if 4 * g * (ell + s) >= n:
            continue  # skipping an optional test cannot drop a required certificate
        if betti(ell, s) ** 2 < 1 << (n // g):
            return "twist" if s else "zero"
    return "witness"


def cases():
    for n in range(11, 18 * 13**2 + 1, 2):
        divisors = [m for m in range(3, n, 2) if n % m == 0]
        if divisors:
            p, m = divisors[0], divisors[-1]
            assert p * m == n and p <= m
            if p >= 17 or m > 18 * p:
                continue
        elif n > 130:
            continue
        for t in range(2, (n + 1) // 2):
            if all(positive(m, t) for m in divisors):
                yield n, t, classify(n, t)


def remainder(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def poly_gcd(x, y):
    while y:
        x, y = y, remainder(x, y)
    return x


def mul(x, y, f):
    w = 0
    while y:
        v = y & -y
        w ^= x << (v.bit_length() - 1)
        y ^= v
    return remainder(w, f)


def power(x, d, f):
    z = 1
    while d:
        if d & 1:
            z = mul(z, x, f)
        x = mul(x, x, f)
        d >>= 1
    return z


@cache
def irreducible(n, tail):
    f = (1 << n) + tail
    assert 0 < tail < 1 << n
    x = 2
    for k in range(1, n + 1):
        x = mul(x, x, f)
        if k < n and n % k == 0 and poly_gcd(x ^ 2, f) != 1:
            return False
    return x == 2


@cache
def first_tail(n):
    for tail in range(3, 1 << n, 2):
        if tail.bit_count() % 2 == 0 and irreducible(n, tail):
            return tail
    raise AssertionError(n)


def delta(n, t, f, x):
    assert 0 <= x < 1 << n
    d = 3 * ((1 << t) + 1)
    return power(x, d, f) ^ power(x ^ 1, d, f)


def small_cases():
    count = 0
    for n in [3, 5, 7, 9] + list(range(4, 20, 2)):
        f = (1 << n) + first_tail(n)
        for t in range(0 if n & 1 else 2, n // 2 + 1):
            image = set()
            for x in range(0, 1 << n, 2):
                z = delta(n, t, f, x)
                if z in image:
                    break
                image.add(z)
            assert (len(image) == 1 << (n - 1)) == (n % 2 == 1 and positive(n, t)), (n, t)
            count += 1
    print(f"Small cases passed for {count} parameter pairs.")


def certificates():
    rows = list(cases())
    counts = Counter(kind for _, _, kind in rows)
    assert counts == dict(short=654, twist=727, zero=3, witness=194), counts
    expected = [(n, t) for n, t, kind in rows if kind == "witness"]
    with Path(__file__).with_name("product.csv").open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == ["n", "t", "tail", "x", "y"]
        for (n, t), row in zip(expected, reader, strict=True):
            a, b, tail, x, y = row
            assert (int(a), int(b)) == (n, t)
            tail = int(tail)
            assert irreducible(n, tail)
            f = (1 << n) + tail
            x, y = int(x, 16), int(y, 16)
            assert x ^ y > 1
            assert delta(n, t, f, x) == delta(n, t, f, y), (n, t)
    print(
        f"Exact bounds and coverage passed for {len(rows)} pairs. "
        f"Checked {len(expected)} collision witnesses through n={expected[-1][0]}."
    )


if __name__ == "__main__":
    threshold_checks()
    small_cases()
    certificates()
    bridge.check()
