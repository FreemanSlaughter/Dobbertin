"""Independent verification of the triple-position Jacobian certificates."""

import csv
import gzip
import operator
from collections import Counter
from functools import lru_cache, reduce
from itertools import permutations
from math import gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O.")

HERE = Path(__file__).resolve().parent
OMIT = {
    5: {(2, 0), (2, 1), (2, 3)},
    7: {(2, 1), (2, 3), (2, 4), (3, 0), (3, 2), (3, 6)},
    11: {(2, 5), (2, 6), (3, 5), (3, 7), (3, 8)},
    13: {(3, 9), (4, 6)},
}


def representatives(p):
    # Compute the normalized orbit key for every ordered initial (b,c).
    keys = set()
    for b in range(2, p):
        maps = [(-v, pow(w - v, -1, p), z) for v, w, z in permutations((0, 1, b))]
        for c in range(p):
            key = min(
                (((z + lft) * fac) % p, ((c + lft) * fac) % p) for lft, fac, z in maps
            )
            keys.add(key)
    omitted = OMIT.get(p, set())
    assert omitted <= keys
    return keys - omitted


def targets():
    sieve = [True] * 756
    for i in range(2, 28):
        if sieve[i]:
            for j in range(i * i, 756, i):
                sieve[j] = False
    primes = [k for k in range(3, 756) if sieve[k]]
    primary = {}
    for p in primes:
        if p > 151:
            break
        if p > 3:
            for b, c in representatives(p):
                primary[p, 1, b, c] = "prime"
        for q in primes:
            if p < q <= max(151, 5 * p):
                primary[p * q, p, q, 0] = "semiprime"
        for k in (2, 3):
            if k == 3 and p > 5:
                continue
            n = p**k
            for b in range(1, p):
                for c in range(p):
                    B, C = min((b, c), (p - b, (c - b) % p))
                    primary[n, 1, n // p * B, n // p * C] = "power"
    del primary[9, 1, 3, 6]
    assert len(primary) == 159240
    return primary


def binary_product(a, b):
    u = 0
    for i in range(7):
        if b & (1 << i):
            u ^= a << i
    while u >= 128:
        u ^= 0b10000011 << (u.bit_length() - 8)
    return u


MULT = [bytes(binary_product(a, b) for b in range(128)) for a in range(128)]
TRANSLATE = [row + bytes(128) for row in MULT]
EXP = [1]
for _ in range(126):
    EXP.append(MULT[2][EXP[-1]])
assert set(EXP) == set(range(1, 128)) and MULT[2][EXP[-1]] == 1
INV = [0] + [row.index(1) for row in MULT[1:]]


def row_rank(rows):
    # Field multiplication by a scalar is a byte translation.
    # Pack the entries into a single integer for a row addition.
    basis = {}
    for v in rows:
        n = len(v)
        line = int.from_bytes(v, "little")
        while line:
            j = (line.bit_length() - 1) // 8
            a = line >> (8 * j)
            if j not in basis:
                scaled = line.to_bytes(n, "little").translate(TRANSLATE[INV[a]])
                assert scaled[j] == 1
                basis[j] = scaled
                break
            line ^= int.from_bytes(basis[j].translate(TRANSLATE[a]), "little")
        assert line, "dependent rows"


def product_at(sites, Z):
    out = 1
    for j in sites:
        out = MULT[out][Z.get(j, 0)]
    return out


def through_site(N, D, t, Z):
    rows = set()
    masks = []
    # Use actual multiplicity in the five-slot expansion, including the square.
    for step in set(D):
        i = (t - step) % N
        rows.add(i)
        slots = [(i + j) % N for j in D]
        remaining = [u for u in slots if u != t]
        value = product_at(remaining, Z)
        if slots.count(t) == 3:
            a = Z[t]
            assert a != 0 and MULT[value][MULT[a][a]] == 1
        else:
            assert slots.count(t) in (1, 2) and value == 1
            masks.append(remaining)

    # All binary sums must be different.
    col = {x: k for k, x in enumerate(sorted(set(reduce(operator.iadd, masks, []))))}
    span = {0}
    for terms in masks:
        mask = 0
        for u in terms:
            mask ^= 1 << col[u]
        assert mask not in span
        span |= {x ^ mask for x in span}
    assert len(masks) <= 4 and all(
        sum(terms.count(x) ** 2 for x in set(terms)) <= 10 for terms in masks
    )
    return rows


@lru_cache(maxsize=8)
def inverse(N, a, b):
    # Extended polynomial division followed by a direct convolution check.
    f = 1 | (1 << N)
    g = 1 | (1 << a) | (1 << b)
    coeff_f, coeff_g = 0, 1
    while g != 1:
        assert g
        while f.bit_length() >= g.bit_length():
            shift = f.bit_length() - g.bit_length()
            f ^= g << shift
            coeff_f ^= coeff_g << shift
        f, g = g, f
        coeff_f, coeff_g = coeff_g, coeff_f
    r = coeff_g
    mask = (1 << N) - 1
    while r > mask:
        r = (r & mask) ^ (r >> N)

    def rotate(k):
        return ((r << k) & mask) | (r >> (N - k))

    assert r ^ rotate(a) ^ rotate(b) == 1
    return format(r, f"0{N}b")[::-1]


def coefficients(i, N, D, Z):
    low = [(i + x) % N for x in D[:3]]
    z = Z.get((i + D[3]) % N, 0)
    sq = MULT[z][z]
    A, B, C = low
    u, v, w = (Z.get(k, 0) for k in low)
    return (
        (A, 1 ^ MULT[sq][MULT[v][w]]),
        (B, 1 ^ MULT[sq][MULT[w][u]]),
        (C, 1 ^ MULT[sq][MULT[u][v]]),
    )


def check(line):
    N, a, b, c, h = map(int, line[:5])
    mode, code = line[5:]
    D = (0, a, b, c, c)
    diff = {(s - t) % N for s in D for t in D}
    assert 0 < h < N and h not in diff and gcd(h, N) == 1
    assert mode in ("D", "S")
    if mode == "D":
        sites = range(N)
    else:
        sites = diff | {(h + x) % N for x in diff}
        if c not in (0, a, b):
            sites -= {0, h}
        sites = sorted(sites)
    exponents = bytes.fromhex(code)
    assert len(sites) == len(exponents) and all(0 < x < 127 for x in exponents)
    Z = {j: EXP[k] for j, k in zip(sites, exponents)}
    assert 1 not in Z.values()
    if mode == "S":
        inv = inverse(N, a, b)
        K = {(j - c) % N for j in Z}
        Drows = {i: coefficients(i, N, D, Z) for i in K}

    for center in (0, h):
        R = through_site(N, D, center, Z)
        mat = []
        if mode == "D":
            for i in range(N):
                if i in R:
                    continue
                v = bytearray(N)
                for j, scalar in coefficients(i, N, D, Z):
                    v[j] = scalar
                mat.append(v)
        else:
            cols = sorted(K | R)
            for i in K - R:
                v = bytearray(len(cols))
                for j, scalar in Drows[i]:
                    for k, x in enumerate(cols):
                        if inv[x - j] == "1":
                            v[k] ^= scalar
                mat.append(v)
        row_rank(mat)


def main():
    expected = targets()
    stats = Counter()
    maxN = max(item[0] for item in expected)
    assert maxN == 113401
    # Q=2^(8N+1) is above (3/2)*4^(4N).
    assert all(
        2 * (1 << (8 * N + 1)) > 3 * 4 ** (4 * N)
        for N in {item[0] for item in expected}
    )
    with gzip.open(HERE / "sites.csv.gz", "rt", encoding="ascii", newline="") as f:
        data = csv.reader(f)
        assert next(data) == ["index", "a", "b", "c", "h", "mode", "powers"]
        for line in data:
            key = tuple(map(int, line[:4]))
            label = expected.pop(key)
            stats[label, line[5]] += 1
            check(line)
    assert not expected
    assert stats == {
        ("prime", "D"): 437,
        ("prime", "S"): 38613,
        ("power", "S"): 118341,
        ("semiprime", "S"): 1849,
    }
    print(
        f"{sum(stats.values())} certificates, {2 * sum(stats.values())} Jacobians, maximum index {maxN}."
    )
    print(sorted(stats.items()))


if __name__ == "__main__":
    main()
