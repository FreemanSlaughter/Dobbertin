"""Exact arithmetic and Jacobian tests for torsion.tex. Requires Python 3.10+."""

from fractions import Fraction
from math import comb, gcd, prod

if not __debug__:
    raise SystemExit("Run with assertions enabled, without -O.")


def labels(p):
    return 1 << (4 * p + 3).bit_length()


def thresholds():
    assert 12 * (48 // 3 + 24) < 4096
    assert 24 * 3 <= 2**9 and 4 * 3 + 2 <= 2**6
    assert Fraction(4, 3) < 4
    for p in range(3, 501, 2):
        N = labels(p)
        M = 4096 * p**4
        assert 4 * p + 4 <= N < 12 * p
        assert 24 * p <= 2 ** (3 * p) and 4 * p + 2 <= 2 ** (2 * p)
        assert Fraction(8 * p * p * 6 * N + 8 * p**3 * 3 * N, M) < 1
        for w in (N // 2 - 1, N // 2 + 1):
            assert gcd(w, N) == 1 and w - 1 >= 2 * p and N - w >= 5


def betti():
    # Independently expand the original alternating coefficients and the
    # positive parity series of Wan and Zhang.
    count = 0
    for p in (3, 5, 7, 11, 13):
        for ell in range(1, 6):
            for s in (ell + 1, 2 * ell + 7, 4 * ell + 1):
                d = p * ell
                b = 2 * p * s + p * ell + ell
                degrees = [(2, 2 * p * s), (3, p * ell), (2 * p + 1, ell)]
                scale = prod(a**r for a, r in degrees)

                def series(shift, d=d, degrees=degrees):
                    h = [1] + [0] * d
                    for a, r in degrees:
                        factor = [
                            (a - shift) ** j * comb(r - 1 + j, j) for j in range(d + 1)
                        ]
                        h = [
                            sum(h[i - k] * factor[k] for k in range(i + 1))
                            for i in range(d + 1)
                        ]
                    return h

                direct = series(0)
                other = series(1)
                total = 0
                for j in range(d + 1):
                    coeff = sum(
                        (-1) ** k * comb(b + j, k) * direct[j - k] for k in range(j + 1)
                    )
                    total += scale * coeff - int(j != 0) * (-1) ** j
                assert total == scale * sum(other[d::-2]) + (d % 2)
                x = Fraction(1, 4 * p)
                upper = (
                    scale
                    * x ** (-d)
                    * prod((1 - (a - 1) * x) ** (-r) for a, r in degrees)
                )
                assert (
                    total - 1
                    <= upper
                    <= (4 * p) ** d * 4 ** (2 * p * s) * 6**d * (4 * p + 2) ** ell
                )
                assert upper <= 2 ** (4 * p * s + 4 * p * p * ell)
                count += 1
    print("Verified", count, "Betti expansions and their rational upper bounds.")


def fixed():
    # At a fixed point every slot carries a Frobenius exponent modulo n.
    count = 0
    for p in (3, 5, 7, 11, 13, 17):
        for m in sorted({3, 5, 15, p, p * p, 3 * p * p, 5 * p + 2}):
            n = p * m
            for ell in (1, 2, 4, 5, 6, 8, 9, 12, 15, 17, 24, 32, 48, 64):
                if gcd(ell, n) != 1:
                    continue
                h = pow(ell, -1, n)
                a = pow(ell, -1, p)

                def slot(i, j, ell=ell, h=h, p=p, m=m, n=n):
                    v, r = divmod(i, ell)
                    return (h * r + v + (j % p) * m) % n

                for i in range(ell):
                    for j in range(p):
                        assert slot(i + m, j - a) == slot(i, j)
                        assert slot(i + ell, j) == (slot(i, j) + 1) % n
                        assert slot(i + ell * m, j - a * ell) == slot(i, j)
                        assert slot(i, j + 1) == (slot(i, j) + m) % n
                assert (
                    len({((i * m) % ell, (-i * a) % p) for i in range(ell * p)})
                    == ell * p
                )
                count += 1
    print("Verified", count, "twisted shift actions, including repeated prime factors.")


# GF(2^17) in the polynomial basis for X^17+X^3+1.
ORDER = (1 << 17) - 1
powers = [0] * ORDER
logs = [-1] * (ORDER + 1)
value = 1
for j in range(ORDER):
    assert 0 < value <= ORDER and logs[value] == -1
    logs[value] = j
    powers[j] = value
    value <<= 1
    if value > ORDER:
        value ^= (1 << 17) + 9
assert value == 1


def mul(x, y):
    return powers[(logs[x] + logs[y]) % ORDER] if x and y else 0


def div(x, y):
    assert y != 0
    return powers[(logs[x] - logs[y]) % ORDER] if x else 0


def frob(x, k):
    return powers[(logs[x] << (k % 17)) % ORDER] if x else 0


def cube(x):
    return mul(x, frob(x, 1))


def independent(rows):
    pivots = {}
    for row in rows:
        while row:
            c = min(row)
            if c not in pivots:
                pivots[c] = row
                break
            ref = pivots[c]
            z = div(row[c], ref[c])
            for j, x in ref.items():
                v = mul(x, z) ^ row.get(j, 0)
                if v:
                    row[j] = v
                else:
                    row.pop(j, None)
        if not row:
            return False
    return True


def check_point(p, A, B, pairs, w, c, L, U, seed):
    N = labels(p)
    assert U % N == 1 and L % N == 0 and 0 < A < p and 0 <= B < p
    assert not pairs or B
    # Use unwrapped blocks. Each selected site determines two neighbours.
    Z = [
        [
            powers[((i * p + j + seed) ** 3 + seed * (73 * i + 163 * j)) % ORDER]
            for j in range(p)
        ]
        for i in range(L)
    ]
    W = [[0] * p for i in range(L)]

    def read(i, j):
        k, h = divmod(i, L)
        return frob(Z[h][j % p], k)

    def put(i, j, x):
        k, h = divmod(i, L)
        assert x
        Z[h][j % p] = frob(x, -k)

    for label, chosen in ((0, 0), (w, c)):
        for i in range(label, L, N):
            x = Z[i][chosen]
            u = powers[((seed + 5 * i + 17) ** 2 + 302 * i) % ORDER] if label else 0
            W[i][chosen] = u
            if not pairs:
                free = 0 if B else A
                other = A if B else 0
                put(
                    i + U,
                    chosen + free,
                    div(
                        1,
                        mul(
                            read(i + U, chosen + other),
                            frob(read(i + U, chosen + B), 1),
                        ),
                    ),
                )
                for j in {chosen, (chosen - A) % p, (chosen - B) % p}:
                    slots = [j, (j + A) % p, (j + B) % p, (j + B) % p]
                    h = slots.count(chosen)
                    assert h in (1, 2, 3)
                    ratio = 1
                    if h == 3:
                        if u:
                            a = 1 ^ cube(1 ^ u)
                            b = cube(x) ^ cube(x ^ u)
                            if not a or not b:
                                return False
                            ratio = div(a, b)
                        else:
                            ratio = div(1, frob(x, 1))
                    for k in slots:
                        if k != chosen:
                            ratio = div(ratio, Z[i][k])
                    put(i - U, j, ratio)
            else:
                for direction, a, b in ((1, A, B), (-1, B, A)):
                    h = i + direction * U
                    edges = [
                        {chosen, (chosen + b) % p},
                        {(chosen - a) % p, (chosen - a + b) % p},
                    ]
                    for j, edge in enumerate(edges):
                        leaf = min(edge - edges[1 - j])
                        mate = next(iter(edge - {leaf}))
                        source = (chosen + (1 - 2 * j) * a) % p
                        put(h, leaf, div(1, mul(Z[i][source], read(h, mate))))

    offsets = (
        ((0, 0), (0, A), (U, 0), (U, B))
        if pairs
        else ((0, 0), (U, 0), (U, A), (U + L, B))
    )

    def ht(i):
        h = i % N
        return (w - 1 - h) * U if h < w else (U if h == w and not pairs else 0)

    q = [(i + ht(i)) // L for i in range(L)]
    rows = []
    retained = []
    for i in range(L):
        for j in range(p):
            slots = []
            for a, b in offsets:
                k, h = divmod(i + a, L)
                idx = (j + b) % p
                delta = q[h] + k - q[i]
                assert delta >= 0
                tight = ht(i) == a + ht(h)
                assert not tight or delta == 0
                z = frob(Z[h][idx], k - q[i])
                t = frob(W[h][idx], k - q[i])
                slots.append((h * p + idx, delta, tight, (1, z, 1 ^ t, z ^ t)))
            # Check the transformed homogeneous equation without cancelling
            # terms, then differentiate every contributing occurrence.
            e = 0
            for a in range(4):
                e ^= mul(
                    mul(slots[0][3][a], slots[1][3][a]),
                    mul(slots[2][3][a], slots[3][3][a]),
                )
            assert e == 0, (i, j, p, A, B, c, pairs)
            row = {}
            short = {}
            for ix, (col, delta, tight, _) in enumerate(slots):
                if delta:
                    continue
                entries = [s[3] for k, s in enumerate(slots) if ix != k]
                a, b, d = entries
                prod3 = mul(mul(a[3], b[3]), d[3])
                for k in (1, 2):
                    value = mul(mul(a[k], b[k]), d[k]) ^ prod3
                    column = 2 * col + k - 1
                    for matrix in (row, short) if tight else (row,):
                        v = matrix.get(column, 0) ^ value
                        if v:
                            matrix[column] = v
                        else:
                            matrix.pop(column, None)
            rows.append(row)
            retained.append(short)
    return independent(retained) and independent(rows)


def jacobians():
    count = equations = 0
    for p in (3, 5, 7, 11, 13, 17):
        N = labels(p)
        for pairs in (False, True):
            for b0 in range(int(pairs), p):
                for sign in (-1, 1):
                    w = N // 2 + sign
                    A = 1 if sign < 0 else p - 1
                    B = b0 * A % p
                    for c in range(p) if p <= 7 else ((b0 + sign) % p,):
                        L = N * (2 if (b0 + sign + c) % 3 == 0 else 1)
                        U = 1 + N * ((p + sign + b0 * 2 + c) % 4)
                        config = (p, A, B, pairs, w, c, L, U)
                        assert any(
                            check_point(*config, seed) for seed in range(1, 15)
                        ), config
                        count += 1
                        equations += p * L
    print(
        "Verified full and retained Jacobians for",
        count,
        "points and",
        equations,
        "equations.",
    )


if __name__ == "__main__":
    thresholds()
    betti()
    fixed()
    jacobians()
