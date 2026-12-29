"""Checks for Local characters in weight four.

The determinant, degree series and finite-field arithmetic use the routines
of the companion two-slope verifier.  Here the classes are relabelled,
both triple orientations are allowed, and the matching is different.
"""

from fractions import Fraction
from itertools import combinations
from itertools import product as cartesian
from math import comb, gcd, isqrt

if not __debug__:
    raise SystemExit("Assertions must be enabled.")


def matrix(D, f):
    A = [[int(i == j) for j in range(D)] for i in range(D)]
    for i in range(D):
        d, j = divmod(i + f, D)
        A[i][j] += 2**d
    return A


def determinant(A):
    # Bareiss with row exchanges.
    A = [r[:] for r in A]
    sign = prev = 1
    for j in range(len(A) - 1):
        if not A[j][j]:
            k = next(k for k in range(j + 1, len(A)) if A[k][j])
            A[j], A[k] = A[k], A[j]
            sign *= -1
        v = A[j][j]
        for k in range(j + 1, len(A)):
            for l in range(j + 1, len(A)):
                A[k][l], r = divmod(v * A[k][l] - A[k][j] * A[j][l], prev)
                assert r == 0
        prev = v
    return sign * A[-1][-1]


def torsion():
    count = 0
    for D in range(1, 25):
        divisors = set()
        for f in range(1, 51):
            g = gcd(D, f)
            cycle = D // g
            det = determinant(matrix(D, f))
            assert det == (1 - (-1) ** cycle * 2 ** (f // g)) ** g and det % 2
            count += 1
            for i in range(D):
                d, j = divmod(i + f, D)
                if i != j:
                    monomials = frozenset(((i, 1), (j, 2**d)))
                    assert monomials not in divisors
                    divisors.add(monomials)
                else:
                    assert d > 0 and f == D * d
    print("Verified", count, "integer determinants and denominator comparisons.")


# The degree series and binary arithmetic are from the companion lines verifier.
def betti():
    """Expand the Wan–Zhang degree bounds directly and after shifting."""
    count = 0
    for L, S in cartesian(range(1, 19), (3, 5, 7, 15, 51, 155)):
        raw = [1] + [0] * L
        for d, k in ((2, 2 * S), (3, 2 * L)):
            for _ in range(k):
                for i in range(1, L + 1):
                    raw[i] += d * raw[i - 1]
        dom = 4**S * 9**L
        upper = 0
        for j in range(L + 1):
            upper += dom * sum(
                (-1) ** i * comb(2 * S + 2 * L + j, i) * raw[j - i]
                for i in range(j + 1)
            )
            upper -= (j > 0) * (-1) ** j
        shifted = sum(
            2**k * comb(2 * L - 1 + k, k) * comb(2 * S - 1 + j - k, j - k)
            for j in range(L, -1, -2)
            for k in range(j + 1)
        )
        assert upper == dom * shifted + L % 2
        assert upper - 1 <= Fraction(243, 2) ** L * Fraction(144, 25) ** S
        assert Fraction(243, 2) ** 2 < 2**14 and Fraction(144, 25) ** 2 < 2**6
        count += 1
    print("Checked", count, "Betti expansions.")


# A direct test of the entire transformed Jacobian, including the extra
# zero-exponent entries that the tight-matching lemma permits us to discard.
# We use ordinary binary-field arithmetic in F_(2^13), with generator X.
M = (1 << 13) - 1
powers = [1]
for _ in range(M - 1):
    x = 2 * powers[-1]
    if x > M:
        x ^= (1 << 13) + 27
    powers.append(x)
logs = {x: i for i, x in enumerate(powers)}
assert len(logs) == M and 0 not in logs and powers[-1] == ((1 << 13) + 27) // 2


def times(x, y):
    return powers[(logs[x] + logs[y]) % M] if x and y else 0


def sqpow(x, j):
    return powers[((1 << (j % 13)) * logs[x]) % M] if x else 0


def full_rank(rows):
    pivots = {}
    for r in rows:
        while r:
            k = min(r)
            if k not in pivots:
                pivots[k] = r
                break
            p = pivots[k]
            z = powers[(logs[r[k]] - logs[p[k]]) % M]
            for j, w in p.items():
                value = r.get(j, 0) ^ times(z, w)
                if value:
                    r[j] = value
                else:
                    r.pop(j, None)
        if not r:
            return False
    return True


assert all(M % d for d in range(2, isqrt(M) + 1))


def product(v):
    return powers[sum(logs[x] for x in v) % M] if all(v) else 0


def solve(D, f, y):
    # Solve the monomial equations in the finite cyclic group by
    # modular Gaussian elimination on the logarithms.
    A = [row + [logs[t]] for row, t in zip(matrix(D, f), y, strict=True)]
    for j in range(D):
        k = next(k for k in range(j, D) if A[k][j] % M)
        A[j], A[k] = A[k], A[j]
        inv = pow(A[j][j], -1, M)
        A[j] = [inv * t % M for t in A[j]]
        for k in range(D):
            if k != j:
                A[k] = [(x - A[k][j] * z) % M for x, z in zip(A[k], A[j])]
    return [powers[row[-1]] for row in A]


def point(kind, D, f, g, w, U, seed, N, origin):
    L = N * D
    F, G = N * f, N * g
    triple = kind in (1, 3)
    offsets = {3: (0, U, U + F, U + G), 1: (0, F, G, U), 2: (0, F, U, U + G)}[kind]
    assert 4 <= w <= N - 4

    def label(i):
        return (i * pow(U, -1, N) - origin) % N

    def val(x, i):
        d, j = divmod(i, L)
        return sqpow(x[j], d)

    def put(x, i, y):
        d, j = divmod(i, L)
        x[j] = sqpow(y, -d)

    Z = [powers[((i + seed) ** 3 + 173 * seed * i) % M] for i in range(L)]
    W = [
        powers[((seed + 2 * i) ** 2 + 110 * i + 1) % M] if label(i) == w else 0
        for i in range(L)
    ]

    def ratio(u, E):
        if label(u) == 0:
            return powers[-sum(logs[val(Z, u + t)] for t in E if t) % M]
        x = [val(W, u + t) for t in E]
        z = [val(Z, u + t) for t in E]
        p = 1 ^ product([1 ^ t for t in x])
        q = product(z) ^ product([s ^ t for s, t in zip(z, x)])
        if not p or not q:
            return 0
        return powers[(logs[p] - logs[q]) % M]

    for c in (0, w):
        sites = range(((origin + c) * U) % N, L, N)
        if triple:
            for u in sites:
                t = ratio(u, (0, F, G))
                if not t:
                    return False
                put(Z, u + U, 1 if kind == 3 else t)
                put(Z, u - U, t if kind == 3 else 1)
        else:
            p = [ratio(u, (0, F)) for u in sites]
            q = [ratio(u, (0, G)) for u in sites]
            if not all(p + q):
                return False
            R, T = solve(D, g, p), solve(D, f, q)
            if f == g:
                assert R == T
            for u, r, t in zip(sites, R, T):
                put(Z, u + U, r)
                put(Z, u - U, t)

    r = w - 1

    def height(i):
        s = label(i)
        weight = (r - s) * U if s <= r else U * int(s == w)
        return (i + weight) // L

    rows = []
    for i in range(L):
        p = height(i)
        factors = []
        for t in offsets:
            k, j = divmod(i + t, L)
            e = height(j) + k - p
            assert e >= 0
            z = sqpow(Z[j], k - p)
            x = sqpow(W[j], k - p)
            factors.append((j, e, (1, z, x ^ 1, z ^ x)))
        value = 0
        for j in range(4):
            value ^= product([A[2][j] for A in factors])
        assert value == 0, (kind, D, f, g, w, i)
        row = {}
        for ix, (j, e, P) in enumerate(factors):
            if e:
                continue
            for v in (1, 2):
                entry = row.get(2 * j + v, 0)
                for c in (v, 3):
                    entry ^= product(
                        [P1[2][c] for k, P1 in enumerate(factors) if k != ix]
                    )
                if entry:
                    row[2 * j + v] = entry
                else:
                    row.pop(2 * j + v, None)
        rows.append(row)
    return full_rank(rows)


def jacobians():
    total = 0
    for N in (9, 10, 15, 16, 17, 22):
        for D in (1, 2, 3, 5):
            L = N * D
            for f, g in ((1, 1), (1, 2), (2, 3), (3, 6), (5, 5), (6, 7)):
                for kind in (1, 2, 3) if f < g else (2,):
                    for w in sorted({4, 5, N - 5, N - 4}):
                        # The two choices include negative and multiple wraps.
                        for U, origin in [
                            (N - 1, 2),
                            (
                                2 * L + next(t for t in range(2, N) if gcd(t, N) == 1),
                                N - 3,
                            ),
                        ]:
                            assert any(
                                point(kind, D, f, g, w, U, s, N, origin)
                                for s in range(1, 20)
                            ), (N, D, kind, f, g, w, U)
                            total += 1
    print(f"Full transformed Jacobian rank at {total} intersections.")


def short_rows():
    roots = [(0, 0, 0), (1, 0, 0), (0, 1, 0), (0, 0, 1)]
    D = {tuple(a - b for a, b in zip(x, y)) for x, y in cartesian(roots, repeat=2)}
    S = {
        tuple(a + b + c for a, b, c in zip(x, y, z))
        for x, y, z in cartesian(D, repeat=3)
    }
    assert max(abs(i) for row in S for i in row) == 3
    assert (
        max(
            abs(x[i] * y[j] - x[j] * y[i])
            for x, y in combinations(S, 2)
            for i, j in combinations(range(3), 2)
        )
        == 9
    )
    c = 0
    for (a, b, d), (x, y, z), (u, v, w) in combinations(S, 3):
        det = a * (y * w - z * v) - b * (x * w - z * u) + d * (x * v - y * u)
        assert abs(det) <= 27
        c += 1
    assert all(e // gcd(e, m) >= 9 for m in range(1, 10) for e in range(73, 119))
    print(f"{len(S)} short rows and {c} three-row determinants checked.")


def private_sites():
    # Work on the incidence supports alone, before any row operations.
    tests = 0
    patterns = set()
    for e in (
        27,
        28,
        29,
        30,
        31,
        32,
        33,
        34,
        35,
        36,
        37,
        38,
        39,
        40,
        41,
        42,
        73,
        74,
        75,
    ):
        for a, b, c in combinations(range(1, e), 3):
            if gcd(e, a, b, c) != 1:
                continue
            U = (0, a, b, c)
            if any(e % h == 0 and len({u % (e // h) for u in U}) == 2 for h in (2, 3)):
                continue
            supports = [{(v - u) % e for v in U if u != v} for u in U]
            D = set.union(*supports)
            # For disjoint supports only one possible count per subset size.
            if len(D) == 12:
                tests += 15
                continue
            pattern = tuple(sorted(sum(1 for t in supports if d in t) for d in D))
            patterns.add(pattern)
            for k in range(1, 5):
                for selected in combinations(supports, k):
                    counted = set()
                    repeated = set()
                    for S in selected:
                        repeated.update(counted & S)
                        counted.update(S)
                    P = counted - repeated
                    assert len(P) >= 2, (e, U)
                    if len(P) == 2:
                        x, y = P
                        assert (x - y) % e not in D, (e, U, x, y)
                    tests += 1
    print(
        f"{tests} selections of supports, including {len(patterns)} nonsimple multiplicity patterns."
    )


def rational_rank(rows):
    # Integer row operations, storing only nonzero entries.
    pivots = {}
    for row in rows:
        v = row.copy()
        while v:
            x = min(v)
            if x not in pivots:
                pivots[x] = v
                break
            p = pivots[x]
            v = {
                i: p[x] * v.get(i, 0) - v[x] * p.get(i, 0) for i in p.keys() | v.keys()
            }
            v = {k: a for k, a in v.items() if a}
    return len(pivots)


def exponent_rows(e, U):
    def row(v, i):
        data = [divmod(v + u - U[i], e) for u in U if u != U[i]]
        assert len({x for q, x in data}) == 3
        shift = min(q for q, x in data)
        return {x: 2 ** (q - shift) for q, x in data}

    window = [row(0, i) for i in range(4)]
    assert rational_rank(window) == 4
    D = set().union(*window)
    numbers = 0
    for i in range(4):
        j = (i + 1) % 4
        for t in D:
            # Only candidates inside the window can be dependent.
            v = (t - U[j] + U[i]) % e
            if not v:
                continue
            extra = row(v, i)
            if extra.keys() <= D:
                assert rational_rank([*window, extra]) == 5, (e, U, v, i)
                numbers += 1
    return numbers


def characters():
    count = candidates = 0
    for e in (73, 74, 75, 80, 81, 84, 90, 96, 128, 353, 354):
        elements = sorted(
            set(range(1, 11))
            | {e // d for d in range(2, 10) if e % d == 0}
            | {e - 1, e - 2, e - 3}
        )
        for a, b, c in combinations(elements, 3):
            if gcd(e, a, b, c) != 1:
                continue
            positions = (0, a, b, c)
            if any(
                e % h == 0 and len({u % h for u in positions}) == 2
                for h in range(9, e + 1)
            ):
                continue
            for U in (positions, (0, a + e, b + 3 * e, c + 6 * e)):
                if U[3] == 3 * U[1] and U[2] == 2 * U[1]:
                    continue
                candidates += exponent_rows(e, U)
                count += 1
    print(f"{count} character matrices and {candidates} three-site containment tests.")


if __name__ == "__main__":
    short_rows()
    private_sites()
    characters()
    torsion()
    betti()
    jacobians()
