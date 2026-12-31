"""Check 88 grid witnesses by evaluating the four original powers.

No solver code, precomputed field tables or external packages are used.
"""

import csv
from collections import Counter
from fractions import Fraction
from functools import cache, lru_cache
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O")


def rank_checks():
    # The one small case outside the interval estimate.
    n, a, b = 21, 14, 9
    for s in (5, 6):

        def bits(t):
            return [((i + n * (i % 2) + t) // n) % 2 for i in range(n)]

        pivots = {}
        for i in range(n):
            row = 0
            for block, v in enumerate([bits(0), bits(s)]):
                j, k = (i + a) % n, (i + b) % n
                x, y, z = v[i], v[j], v[k]
                assert x**3 * y * z + (1 - x) ** 3 * (1 - y) * (1 - z) == 0
                # Formal gradient of the original quartic after cancellation.
                dx = x**2 * y * z ^ (1 - x) ** 2 * (1 - y) * (1 - z)
                dy = x**3 * z ^ (1 - x) ** 3 * (1 - z)
                dz = x**3 * y ^ (1 - x) ** 3 * (1 - y)
                row |= ((dx << i) | (dy << j) | (dz << k)) << (n * block)
            while row and row.bit_length() in pivots:
                row ^= pivots[row.bit_length()]
            assert row
            pivots[row.bit_length()] = row
        assert len(pivots) == 21
    # Integer upper bounds on the relative Cafure–Matera error at R=15.
    R = 15
    assert 2 * (R + 1) * 2 ** (4 * R) < 2 ** (9 * R)
    assert (
        Fraction(1, 2 ** (R // 2))
        + Fraction(5, 2 ** (R // 3))
        + Fraction(2, 2 ** (7 * R))
        < 1
    )
    print("Both rank-21 tests and the counting constants passed.")


def red(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def binary_gcd(x, y):
    while y:
        x, y = y, red(x, y)
    return x


@lru_cache(maxsize=32768)
def mul(x, y, f):
    z = 0
    while x:
        if x & 1:
            z ^= y
        x >>= 1
        y <<= 1
    return red(z, f)


@cache
def base(h, t):
    assert 0 < t < 1 << h and t & 1
    f = (1 << h) | t
    x = 2
    for k in range(1, h + 1):
        x = mul(x, x, f)
        if k <= h // 2:
            assert binary_gcd(f, x ^ 2) == 1
    assert x == 2
    return f


def plain(h, i, j, data):
    t, m, x, y, b, c, z = data
    n = 15 * h
    assert 2 <= m <= n and n % m == 0 and b == c == z == 0
    f = base(m, t)
    assert 0 <= x < 1 << m and 0 <= y < 1 << m and x ^ y > 1
    u = 5 * h * (2 * i % 3)
    v = 3 * h * (2 * j % 5)
    d = 3 + (1 << u) + (1 << v)

    def power(w):
        out = 1
        for bit in bin(d)[2:]:
            out = mul(out, out, f)
            if bit == "1":
                out = mul(out, w, f)
        return out

    assert power(x) ^ power(x ^ 1) == power(y) ^ power(y ^ 1)


def unpack(x, h, deg):
    assert 0 <= x < 1 << (h * deg)
    return tuple((x >> (h * i)) & ((1 << h) - 1) for i in range(deg))


def contraction(v, w, f):
    z = 0
    for x, y in zip(v, w, strict=True):
        if x and y:
            z ^= mul(x, y, f)
    return z


@cache
def extension(h, f, p, P):
    """Return powers of the generator and the relative Frobenius matrix."""
    g = unpack(P, h, p + 1)
    assert g[-1] == 1 and g[0]
    powers = [(1,) + (0,) * (p - 1)]
    for _ in range(2 * p - 2):
        prev = powers[-1]
        v = (0,) + prev[:-1]
        powers.append(tuple(x ^ mul(prev[-1], y, f) for x, y in zip(v, g[:-1])))
    columns = list(zip(*powers))

    def square(v):
        return tuple(
            contraction(col[::2], [mul(x, x, f) for x in v], f) for col in columns
        )

    # Compute the complete matrix of Frob^h on the quotient, even
    # before knowing whether it is a field.
    A = powers[:p]
    for _ in range(h):
        A = [square(v) for v in A]
    M = tuple(zip(*A))

    def apply(v):
        return tuple(contraction(line, v, f) for line in M)

    w = powers[1]
    assert apply(w) != w
    for _ in range(p):
        w = apply(w)
    # The modulus thus divides X^(Q^p)-X, but not X^Q-X.
    # Since p is prime and the degree equals p, it is irreducible.
    assert w == powers[1]
    return tuple(powers), M


def tensor(h, i, j, p, data):
    assert p in (3, 5)
    q = 15 // p
    t, F, A, G, B, V, Z = data
    f = base(h, t)
    powers1, M = extension(h, f, p, F)
    powers2, N = extension(h, f, q, G)
    a, b, v, z = (unpack(W, h, d) for W, d in ((A, p), (B, q), (V, q), (Z, q)))
    zero = (0,) * q
    one = (1,) + zero[1:]
    assert z not in (zero, one)

    # The relative degrees p,q are coprime.  Products of the two power
    # bases form a basis of the field of binary degree 15h.
    def times(x, y):
        w = [[0] * (2 * q - 1) for _ in range(2 * p - 1)]
        for k, r in enumerate(x):
            for l, c in enumerate(r):
                if c:
                    for s, row in enumerate(y):
                        for t, cc in enumerate(row):
                            if cc:
                                w[k + s][l + t] ^= mul(c, cc, f)
        out = []
        for col in zip(*powers1):
            temp = [contraction(col, u, f) for u in zip(*w)]
            out.append(tuple(contraction(temp, line, f) for line in zip(*powers2)))
        return tuple(out)

    def product(u, w, y):
        return tuple(
            tuple(mul(aa, bb, f) ^ (y[l] if k == 0 else 0) for l, bb in enumerate(w))
            for k, aa in enumerate(u)
        )

    def frob(W, k, J):
        for _ in range(k):
            W = tuple(contraction(line, W, f) for line in J)
        return W

    # Independently reduce the two bit positions modulo both extension degrees.
    u = 5 * (2 * i % 3)
    w = 3 * (2 * j % 5)
    assert (u % 3, u % 5, w % 3, w % 5) == (i, 0, 0, j)
    total = [[0] * q for _ in range(p)]
    for shift in (zero, one, z, tuple(x ^ y for x, y in zip(z, one))):
        c = tuple(r ^ s for r, s in zip(v, shift))

        def at(k, c=c):
            return product(frob(a, k % p, M), frob(b, k % q, N), frob(c, k % q, N))

        x = at(0)
        r = times(times(x, x), times(x, times(at(u), at(w))))
        for k, row in enumerate(r):
            for l, d in enumerate(row):
                total[k][l] ^= d
    assert not any(any(row) for row in total), (h, i, j)


def main():
    rank_checks()
    H = sorted({3**i * 5**j for i in range(6) for j in range(5) if 3**i * 5**j < 135})
    assert H == [1, 3, 5, 9, 15, 25, 27, 45, 75, 81, 125]
    kinds = Counter()
    with (
        Path(__file__)
        .with_name("certificates.csv")
        .open(newline="", encoding="ascii") as stream
    ):
        rows = csv.reader(stream)
        assert next(rows) == [
            "h",
            "i",
            "j",
            "p",
            "tail",
            "f_or_m",
            "a_or_x",
            "g_or_y",
            "b",
            "nu",
            "z",
        ]
        for h in H:
            for i in (1, 2):
                for j in range(1, 5):
                    a, b, c, p, *data = map(int, next(rows))
                    assert (a, b, c) == (h, i, j)
                    if p == 0:
                        plain(h, i, j, data)
                    else:
                        tensor(h, i, j, p, data)
                    kinds[p] += 1
        assert next(rows, None) is None
    assert kinds[0] == 22 and kinds[3] + kinds[5] == 66
    print("Verified 88 collisions for orders 3 and 5 through degree 1875.", dict(kinds))


if __name__ == "__main__":
    main()
