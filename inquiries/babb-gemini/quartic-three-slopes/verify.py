#!/usr/bin/env python3
"""Deterministic arithmetic checks accompanying three.tex. Python 3.10+."""
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import comb, gcd, isqrt

if not __debug__:
    raise RuntimeError("Run without -O")


@cache
def label_count(B):
    lower = max(100 * B, 4 * B**2 + 10 * B)
    for N in range(lower + 1, 2 * lower):
        if all(N % j for j in range(2, isqrt(N) + 1)):
            assert N + 1 <= 100 * B**2
            return N
    raise AssertionError(B)


def bound(D, slopes, constants):
    """Uniform bound in the theorem, together with actual lifting constants."""
    assert D > 0 and len(slopes) == len(constants) == 4 and len(set(slopes)) == 3
    H = max(4, D, max(slopes) - min(slopes), max(constants) - min(constants))
    M = (1 << 24) * H**7
    sign = 1 if slopes.count(min(slopes)) == 1 else -1
    b0, c0 = min((sign * j, c) for j, c in zip(slopes, constants))
    g = gcd(*(sign * j - b0 for j in slopes))
    pairs = sorted(((sign * j - b0)//g, c - c0) for j, c in zip(slopes, constants))
    zero, a, B = sorted(set(j for j, _ in pairs))
    assert zero == 0 and gcd(a, B) == 1 and g * B <= H
    c = {j: k for j, k in reversed(pairs)}
    rep, gap = max((j, k - c[j]) for j, k in pairs if k > c[j])
    assert 0 < gap <= H
    N = label_count(B)
    k, l = sorted((a, B), key=lambda j: F(c[j], j))
    gamma = F(-c[k], k)
    delta = c[l] + l * gamma
    assert delta >= 0 and abs(gamma) <= F(H, k)
    if delta:
        assert delta >= F(1, k)
    width = min(F(1), delta / ((N + 1) * k)) if delta else F(1)
    x = F(1, 2 * N * (26 * H + 6 * delta))
    y = x * (gamma + width / 2)
    eps = x * width / (8 * (1 + abs(gamma)))
    m = 1 // eps + 1
    assert m >= 1024 and F(1, m) < eps
    assert (26 * H + 6 * delta) * (1 + abs(gamma)) <= 56 * (N + 1) * H**3 * width
    assert g * m <= 896 * g * N * (N + 1) * H**3 + g <= 8960000 * H**7 + H < M
    for px, py in product((x - eps, x + eps), (y - eps, y + eps)):
        z = py / px
        assert 0 < px < 1 and gamma < z < gamma + width
        assert 14 * D * N * px + 6 * N * max(j * py + v * px for j, v in pairs) <= F(9, 16)
        heights = {j: (c[j] + j * z) / D for j in c}
        if delta:
            assert heights[l] > (N + 1) * heights[k] > 0
        else:
            assert heights[l] / l == heights[k] / k > 0
    return M, g * m, a, B, rep, F(gap, D), N


def coefficients():
    # Two independent expansions of the compact Betti bound.
    assert F(243, 2) ** 2 < 2**14 and F(144, 25) ** 2 < 2**6
    n = 0
    for ell in range(1, 17):
        for s in range(1, 2 * ell + 2):
            r = 2 * (ell + s)
            prod = 4**s * 9**ell
            h = [sum(comb(2 * s + j - 1, j) * 2**j *
                     comb(2 * ell + i - j - 1, i - j) * 3**(i - j)
                     for j in range(i + 1)) for i in range(ell + 1)]
            raw = sum(prod * sum((-1)**i * comb(r + j, i) * h[j - i]
                                 for i in range(j + 1)) - (j > 0) * (-1)**j
                      for j in range(ell + 1))
            shifted = [1] + [0] * ell
            for v in [1] * (2 * s) + [2] * (2 * ell):
                for j in range(1, ell + 1):
                    shifted[j] += v * shifted[j - 1]
            assert raw == ell % 2 + prod * sum(shifted[ell::-2])
            assert raw - 1 < F(243, 2)**ell * F(144, 25)**s
            n += 1
    return n


def lift_tests():
    n = 0
    for B in range(2, 11):
        for a in range(1, B):
            if gcd(a, B) != 1:
                continue
            for rep, D, sign, val in product((a, B), (1, 2, 5), (-1, 1), range(5)):
                ca, cb = [(0, 0), (1, 0), (0, 1), (-13, 7), (23, -47)][val]
                gap = (1, D, D + 1, 3, 5)[val]
                slopes = [17 + sign * (val + 1) * j for j in (0, a, B, rep)]
                constants = [0, ca, cb, (ca if rep == a else cb) + gap]
                bound(D, slopes, constants)
                n += 1
    return n


# F_{2^17}. The full cycle verifies that the chosen modulus defines a field.
PERIOD = (1 << 17) - 1
EXP = []
LOG = [-1] * (PERIOD + 1)
z = 1
for i in range(PERIOD):
    assert z and LOG[z] == -1
    LOG[z] = i
    EXP.append(z)
    z <<= 1
    if z > PERIOD:
        z ^= (1 << 17) | 9
assert z == 1 and min(LOG[1:]) == 0


def mult(x, y):
    return EXP[(LOG[x] + LOG[y]) % PERIOD] if x and y else 0


def divide(x, y):
    assert y
    return EXP[(LOG[x] - LOG[y]) % PERIOD] if x else 0


def frob(x, s):
    return EXP[(LOG[x] << (s % 17)) % PERIOD] if x else 0


def prod(vals):
    v = 1
    for x in vals:
        v = mult(v, x)
    return v


def rank(rows):
    """Sparse field elimination without a prescribed pivot order."""
    pivots = {}
    for row in rows:
        row = row.copy()
        while row:
            col = min(row)
            if col not in pivots:
                pivots[col] = row
                break
            other = pivots[col]
            scalar = divide(row[col], other[col])
            for j, x in other.items():
                y = row.get(j, 0) ^ mult(scalar, x)
                if y:
                    row[j] = y
                else:
                    row.pop(j, None)
    return len(pivots)


def character_test(ell, N, U, offsets, labels):
    """Check saturation questions by rational Gaussian elimination."""
    def vector(i, skip):
        v = {}
        for b in offsets:
            if b != skip:
                q, k = divmod(i + b - skip, ell)
                v[k] = v.get(k, 0) + F(2)**q
        return v

    basis = {}

    def reduce(v):
        while v and min(v) in basis:
            k = min(v)
            w = basis[k]
            scalar = v[k] / w[k]
            for j, x in w.items():
                y = v.get(j, 0) - scalar * x
                if y:
                    v[j] = y
                else:
                    v.pop(j, None)
        return v

    for label in labels:
        for i in range(label, ell, N):
            for d in U.values():
                v = reduce(vector(i, d))
                assert v
                basis[min(v)] = v
    for i in range(ell):
        if i % N not in labels:
            for d in U.values():
                assert reduce(vector(i, d))
    return 3 * ell


def geometry(a, B, rep, mult_ell, gap, mode, direction):
    """Construct actual points, check the equations, and differentiate them."""
    N = label_count(B)
    ell, Fgap = N * mult_ell, N * gap
    w = (N + direction) // 2
    labels = {0, w}
    U = {0: 0, a: a, B: B}
    if mode:
        k, other = mode, (B if mode == a else a)
        U[other] += 2 * N * k
        assert U[other] > (N + 1) * U[k]
        walk = [0]
        while walk[-1] not in {(w - j) % N for j in U}:
            walk.append((walk[-1] + k) % N)
            assert len(walk) <= N
        assert w not in walk and (w + k) % N not in walk
        H = {t: i * U[k] for i, t in enumerate(walk[::-1])}
        H[w] = U[k]
    else:
        step = N + 1
        U = {j: j * step for j in U}
        R = w - B
        assert R - B > (B - 1) * a
        reachable = {B}
        for i in range(B, R):
            if i in reachable:
                reachable.update((i + a, i + B))
        assert R in reachable
        H = {i: (R - i) * step for i in range(R + 1)}
        H[w] = U[a]
    offsets = tuple(U.values()) + (U[rep] + Fgap,)
    assert len(set(offsets)) == 4
    count = character_test(ell, N, U, offsets, labels)

    for i in range(ell):
        q, j = divmod(i + Fgap, ell)
        assert ell + i < (ell + j) << q
    for i in range(N):
        for b in offsets:
            assert H.get(i, 0) <= b + H.get((i + b) % N, 0)
        assert H.get(i, 0) < offsets[-1] + H.get((i + offsets[-1]) % N, 0)

    def trial(seed):
        # Each field point is specified by its deterministic integer seed.
        def element():
            nonlocal seed
            seed = (6364136223846793005 * seed + 1442695040888963407) % 2**64
            return 1 + ((seed >> 13) % PERIOD)

        Z = [element() for _ in range(ell)]
        W = [element() if i % N == w else 0 for i in range(ell)]

        def read(data, i):
            q, j = divmod(i, ell)
            return frob(data[j], q)

        def assign(i, x):
            q, j = divmod(i, ell)
            Z[j] = frob(x, -q)

        # The class at zero is specialized and the class at w remains active.
        single = B if rep == a else a
        for label in labels:
            for j in (0, a, B):
                for u in range(label, ell, N):
                    rhs = 1
                    if j == rep:
                        zh = read(Z, u + Fgap)
                        if label == 0:
                            rhs = divide(1, zh)
                        else:
                            wh = read(W, u + Fgap)
                            a1 = W[u] ^ wh ^ mult(W[u], wh)
                            b1 = mult(Z[u], wh) ^ mult(zh, W[u]) ^ mult(W[u], wh)
                            if not a1 or not b1:
                                return False
                            rhs = divide(a1, b1)
                    solve = U[single] if j == 0 else 0
                    known = prod(read(Z, u + b - U[j]) for b in offsets
                                 if b % N != j and b != solve)
                    assign(u + solve - U[j], divide(rhs, known))

        full, tight = [], []
        for i in range(ell):
            p = (i + H.get(i % N, 0)) // ell
            z = [frob(read(Z, i + b), -p) for b in offsets]
            v = [frob(read(W, i + b), -p) for b in offsets]
            columns = [[1] * 4, z, [x ^ 1 for x in v], [x ^ y for x, y in zip(z, v)]]
            assert prod(columns[0]) ^ prod(columns[1]) ^ prod(columns[2]) ^ prod(columns[3]) == 0
            row, thin = {}, {}
            for j, b in enumerate(offsets):
                q, k = divmod(i + b, ell)
                d = (k + H.get(k % N, 0)) // ell + q - p
                assert d >= 0
                if d:
                    continue
                terms = [prod(x for t, x in enumerate(c) if t != j) for c in columns]
                for h, val in ((k, terms[1] ^ terms[3]), (k + ell, terms[2] ^ terms[3])):
                    if val:
                        assert h not in row
                        row[h] = val
                        if H.get(i % N, 0) == b + H.get(k % N, 0):
                            thin[h] = val
            full.append(row)
            tight.append(thin)
        if rank(tight) < ell:  # A specialization may lie on a closed degeneracy locus.
            return False
        assert rank(full) == ell
        return True

    assert any(trial(seed) for seed in range(1, 33))
    return count


def main():
    lists = coefficients()
    boxes = lift_tests()
    chars = examples = 0
    for a, B, factor, gap in ((1, 2, 2, 1), (1, 2, 2, 2), (2, 3, 3, 4),
                               (2, 3, 4, 2), (3, 5, 2, 3), (1, 3, 3, 2)):
        for rep, style, direction in product((a, B), (0, a, B), (-1, 1)):
            chars += geometry(a, B, rep, factor, gap, style, direction)
            examples += 1
    print(f"Checked {lists} Betti lists and {boxes} lifting boxes.")
    print(f"Checked {chars} character vectors and both Jacobian ranks in {examples} examples.")


if __name__ == '__main__':
    main()
