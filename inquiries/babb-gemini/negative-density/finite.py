"""Recompute the first maximum at order three by polynomial basis arithmetic."""

import csv
import re
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def rem(a, f):
    while a.bit_length() >= f.bit_length():
        a ^= f << (a.bit_length() - f.bit_length())
    return a


def mul(a, b, f):
    y = 0
    while b:
        if b & 1:
            y ^= a
        a <<= 1
        b >>= 1
    return rem(y, f)


def power(x, d, f):
    y = 1
    for bit in bin(d)[2:]:
        y = mul(y, y, f)
        if bit == "1":
            y = mul(y, x, f)
    return y


def field(n, tail):
    assert 0 < tail < 1 << n and tail & 1
    f = (1 << n) ^ tail
    x = 2
    for i in range(1, n + 1):
        x = mul(x, x, f)
        if i < n and n % i == 0:
            u, v = f, x ^ 2
            while v:
                u, v = v, rem(u, v)
            assert u == 1
    assert x == 2
    return f


def inverse(x, f):
    a, b, u, v = x, f, 1, 0
    while a != 1:
        assert a
        k = a.bit_length() - b.bit_length()
        if k < 0:
            k = -k
            a, b, u, v = b, a, v, u
        a ^= b << k
        u ^= v << k
    return rem(u, f)


def census(n, tail):
    t = pow(3, -1, n)
    assert n <= 26
    q = 1 << n
    f = field(n, tail)
    d = q - 2 - (1 << t)

    # Two tables give the squaring map, two give x -> x^(2^t).
    def tables(s):
        low, high = [], []
        for p in (0, 13):
            table = [0] * 8192
            for j in range(1, 8192):
                b = j & -j
                if j == b:
                    table[j] = power(b << p, 1 << s, f)
                else:
                    table[j] = table[b] ^ table[j - b]
            if p:
                high = table
            else:
                low = table
        return low, high

    a, b = tables(1)
    c, e = tables(t)
    seen = bytearray(q >> 1)
    counts = bytearray(q)
    seen[0] = counts[1] = 1
    orbits = 0
    for pair in range(1, q >> 1):
        if seen[pair]:
            continue
        orbits += 1
        x = pair << 1
        z = c[x & 8191] ^ e[x >> 13]
        p = mul(x, z, f)
        y = inverse(p, f) ^ inverse(p ^ x ^ z ^ 1, f)
        if orbits <= 12 or n <= 13:
            assert y == power(x, d, f) ^ power(x ^ 1, d, f)
        while not seen[x >> 1]:
            seen[x >> 1] = 1
            counts[y] += 1
            x = a[x & 8191] ^ b[x >> 13]
            y = a[y & 8191] ^ b[y >> 13]
        assert x >> 1 == pair

    distribution = Counter(counts)
    assert counts[0] == int(n % 2 == 0)
    assert counts[1] == 1
    assert sum(seen) == q // 2 == sum(i * v for i, v in distribution.items())
    assert max(distribution) <= 9
    return (n, t, tail, orbits, *(distribution[i] for i in range(10)))


def check():
    with (HERE / "histogram.csv").open() as fd:
        header, *rows = csv.reader(fd)
    assert header == ["n", "t", "tail", "nonzero_pair_orbits"] + [
        "N" + str(i) for i in range(10)
    ]
    assert [int(r[0]) for r in rows] == [n for n in range(4, 28) if n % 3]
    source = (HERE / "density.tex").read_text()
    appendix = source.split(r"\label{cor:first}")[1]
    raw = re.findall(r"(?:^|\n)\s*(n|\\max r_b)\s*&([0-9& ]+)", appendix)
    assert [x[0] for x in raw] == ["n", r"\max r_b"] * 2
    table = {}
    for first, second in (raw[:2], raw[2:]):
        degrees = [int(x) for x in first[1].split("&")]
        maxima = [int(x) for x in second[1].split("&")]
        assert len(degrees) == len(maxima) == 8
        table.update(zip(degrees, maxima))
    total = orbits = 0
    for row in rows:
        expected = tuple(map(int, row))
        n, t, tail, num, *freq = expected
        assert expected == census(n, tail)
        assert len(freq) == 10 and freq[8:] == [0, 0]
        assert max(i for i, v in enumerate(freq) if v) == table[n]
        total += 1 << (n - 1)
        orbits += num
    assert total == 57_521_880 and orbits == 2_286_824
    print(f"Recounted all {total:,} pairs. No earlier nine-pair fiber.")
    with (HERE / "nine.csv").open() as fd:
        head, *hits = csv.reader(fd)
    assert head == ["n", "t", "tail", "b"] + [f"x{i}" for i in range(1, 10)]
    degrees = []
    for hit in hits:
        n, t, tail, b, *xs = map(int, hit)
        degrees.append(n)
        if n == 28:
            assert (t, tail, b) == (19, 3, 34385096)
            assert all(str(v) in appendix for v in [b, *xs])
        assert n % 3 and 0 < t < n and 3 * t % n == 1 and 1 < b < 1 << n
        f = field(n, tail)
        assert len(xs) == 9 and len({x >> 1 for x in xs}) == 9
        d = (1 << n) - 2 - (1 << t)
        for x in xs:
            assert 1 < x < 1 << n and x % 2 == 0
            assert power(x, d, f) ^ power(x ^ 1, d, f) == b
    assert degrees == [28, 32, 34, 35, 37]
    print("Full nine-pair witnesses in degrees", degrees)
