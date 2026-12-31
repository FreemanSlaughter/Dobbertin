"""Prime degrees at order three. An independent power-orbit census."""

import csv
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required.")


def rem(x, y):
    while x.bit_length() >= y.bit_length():
        x ^= y << (x.bit_length() - y.bit_length())
    return x


def mul(x, y, f):
    p = 0
    while x:
        k = x & -x
        p ^= k * y
        x -= k
    return rem(p, f)


def power(x, d, f):
    z = 1
    for bit in bin(d)[2:]:
        z = mul(z, z, f)
        if bit == "1":
            z = mul(z, x, f)
    return z


def modulus(n, a):
    assert 2 < n < 32 and all(n % i for i in range(2, isqrt(n) + 1))
    f = (1 << n) ^ a
    assert 1 < a < 1 << n and a % 2 == 1 and a.bit_count() == 2
    assert power(2, 1 << n, f) == 2 and f.bit_count() % 2
    m = (1 << n) - 1
    s = m
    for p in range(2, isqrt(m) + 1):
        if s % p == 0:
            assert power(2, m // p, f) != 1
            while s % p == 0:
                s //= p
    if s > 1:
        assert power(2, m // s, f) != 1
    return f


def lin(columns):
    """Three lookup tables for binary columns indexed by 11 input bits."""
    cols = columns + [0] * (33 - len(columns))
    tables = []
    for start in (0, 11, 22):
        t = [0]
        for v in cols[start : start + 11]:
            t += [x ^ v for x in t]
        tables.append(t)
    return tuple(tables)


def normal(n, f):
    # Coordinates L(w), L(w^2), ... . Require independence.
    for a in range(1, 1 << n, 2):
        cols = []
        pivots = {}
        for i in range(n):
            x = 1 << i
            w = 0

            for j in range(n):
                w |= ((a & x).bit_count() & 1) << j
                x = mul(x, x, f)
            cols.append(w)
            while w and w.bit_length() in pivots:
                w ^= pivots[w.bit_length()]
            if not w:
                break
            pivots[w.bit_length()] = w
        else:
            assert cols[0] == (1 << n) - 1
            return lin(cols)
    raise AssertionError("No cyclic coordinate system")


def orbit_representatives(n):
    """Lexicographic binary Lyndon words of length exactly n."""
    mask = (1 << n) - 1
    a = 0
    while a < mask:
        a += 1
        # The low set bit ends the new prefix. Repeat it to length n.
        if a & 1:
            yield a
        else:
            k = n + 1 - (a & -a).bit_length()
            while k < n:
                a |= a >> k
                k *= 2


def test_orbits():
    for n in range(2, 14):
        mask = (1 << n) - 1
        direct = [
            a
            for a in range(1, mask)
            if all(a < ((a << i) & mask | a >> (n - i)) for i in range(1, n))
        ]
        assert list(orbit_representatives(n)) == direct


def expanded(z):
    return sum(((z >> j) & 1) << (5 * j) for j in range(z.bit_length()))


def collapse_masks():
    # Bit at 5i goes to i, in six conditional shifts.
    m = []
    pos = [5 * i for i in range(61)]
    for k in range(6):
        pos = [p - (4 << k) if (1 << k) & i else p for i, p in enumerate(pos)]
        m.append(sum(1 << p for p in pos))
    assert pos == list(range(61))
    return m


def census(n, tail, debug=False):
    f = modulus(n, tail)
    M = (1 << n) - 1
    t = pow(3, -1, n)
    shift = tail.bit_length() - 1
    assert shift * 2 < n
    # For w=g^e the derivative is (1 + trace_t(w)) * g^(-e*(1+2^t)).
    trace = 0
    prefix = []
    for i in range(n):
        x = 1 << i
        s = 0
        for j in range(n):
            if j == t:
                prefix.append(expanded(s))
            s ^= x
            x = mul(x, x, f)
        assert s in (0, 1)
        trace |= s << i
    p0, p1, p2 = lin(prefix)
    n0, n1, n2 = normal(n, f)
    a0, a1, a2 = lin([1 << (5 * i) for i in range(n)])
    mask = expanded((1 << 61) - 1)
    m0, m1, m2, m3, m4, m5 = collapse_masks()

    # Multiplication by powers for the most frequent steps.
    k = -(1 + (1 << t))
    cache = {}

    def update(z, gap):
        if gap > 512:
            return mul(z, power(2, (gap * k) % M, f), f)
        if gap not in cache:
            r = power(2, (gap * k) % M, f)
            cache[gap] = lin([rem(r << i, f) for i in range(n)])
        t0, t1, t2 = cache[gap]
        return t0[z & 2047] ^ t1[z >> 11 & 2047] ^ t2[z >> 22]

    seen = traced = 0
    last = accepted = 0
    w = weight = 1
    counts = bytearray(1 << (n - 2))
    bins = [0] * 10
    bins[1] = 1
    for e in orbit_representatives(n):
        jump = e - last
        last = e
        assert jump > 0
        seen += 1
        # Multiplication by X^jump in the trinomial basis.
        if jump <= n - shift:
            high = w >> (n - jump)
            w = ((w << jump) & M) ^ high ^ (high << shift)
        else:
            w = power(2, e, f)
        if (w & trace).bit_count() & 1:
            continue
        traced += 1
        weight = update(weight, e - accepted)
        accepted = e
        # Five-bit spacing separates all carryless convolution coefficients.
        x = 1 ^ p0[w & 2047] ^ p1[w >> 11 & 2047] ^ p2[w >> 22]
        y = a0[weight & 2047] ^ a1[weight >> 11 & 2047] ^ a2[weight >> 22]
        a = (x * y) & mask
        a = (a | a >> 4) & m0
        a = (a | a >> 8) & m1
        a = (a | a >> 16) & m2
        a = (a | a >> 32) & m3
        a = (a | a >> 64) & m4
        a = (a | a >> 128) & m5
        z = a >> n
        a = (a & M) ^ z ^ (z << shift)
        z = a >> n
        b = (a & M) ^ z ^ (z << shift)
        if debug or traced <= 25:
            assert w == power(2, e, f) and weight == power(2, e * k % M, f)
            v = w
            tr = 0
            for _ in range(t):
                tr ^= v
                v = mul(v, v, f)
            assert b == mul(1 ^ tr, weight, f)
        # A nonconstant circular word has a start 01, with 1 low and 0 high.
        bits = n0[b & 2047] ^ n1[b >> 11 & 2047] ^ n2[b >> 22]
        assert 0 < bits < M
        start = bits & ~((bits << 1) | (bits >> (n - 1)))
        doubled = bits | (bits << n)
        best = M
        while start:
            bit = start & -start
            r = (doubled >> (bit.bit_length() - 1)) & M
            best = min(best, r)
            start ^= bit

        assert best & 1 and best < 1 << (n - 1)
        row = best >> 1
        old = counts[row]
        assert old < 9
        counts[row] = old + 1
        bins[old] -= n
        bins[old + 1] += n
    assert n * seen == M - 1 and n * traced == (M - 1) // 2
    bins[0] += M
    assert sum(bins) == M + 1 and sum(i * c for i, c in enumerate(bins)) == 1 << (n - 1)
    return [n, t, tail, traced, *bins]


def small():
    test_orbits()
    for n, tail in ((5, 5), (7, 3), (11, 5), (17, 9)):
        expected = census(n, tail, True)
        f = (1 << n) | tail
        t = pow(3, -1, n)
        d = (1 << n) - 2 - (1 << t)
        count = [0] * (1 << n)
        for x in range(0, 1 << n, 2):
            count[power(x, d, f) ^ power(x + 1, d, f)] += 1
        assert [count.count(r) for r in range(10)] == expected[4:]
        print(n, "small direct check passed", flush=True)


def check_odd():
    with Path(__file__).with_name("odd.csv").open() as f:
        head, *rows = csv.reader(f)
    assert head == ["n", "t", "tail", "b"] + [f"x{i}" for i in range(1, 10)]
    assert [int(r[0]) for r in rows] == [35, 37]
    for row in rows:
        n, t, tail, b, *xs = map(int, row)
        assert gcd(n, 3) == 1 and 0 < t < n and 3 * t % n == 1
        assert 0 < tail < 1 << n and 1 < b < 1 << n
        f = (1 << n) | tail
        h = 2
        for j in range(1, n + 1):
            h = mul(h, h, f)
            if j < n and n % j == 0:
                u, v = f, h ^ 2
                while v:
                    u, v = v, rem(u, v)
                assert u == 1
        assert h == 2 and len(xs) == len({x >> 1 for x in xs}) == 9
        d = (1 << n) - 2 - (1 << t)
        for x in xs:
            assert 1 < x < 1 << n
            assert power(x, d, f) ^ power(x ^ 1, d, f) == b
        print(n, "witness verified", flush=True)


if __name__ == "__main__":
    check_odd()
    small()
    with Path(__file__).with_name("histogram.csv").open() as src:
        header, *rows = csv.reader(src)
    assert header == ["n", "t", "tail", "nonzero_pair_orbits"] + [
        f"N{i}" for i in range(10)
    ]
    assert [int(row[0]) for row in rows] == [29, 31]
    for row in rows:
        expected = list(map(int, row))
        n, t, tail, orbits, *bins = expected
        assert len(bins) == 10 and bins[7] > 0 and bins[8:] == [0, 0]
        assert census(n, tail) == expected
        print("Verified", n, orbits, "nonzero pair orbits, maximum seven", flush=True)
