"""Exact checks for two.tex, including actual field-valued intersection points."""

from fractions import Fraction
from itertools import combinations_with_replacement
from itertools import product as cartesian
from math import comb, gcd, isqrt

if not __debug__:
    raise SystemExit("Run without -O")


def constants():
    assert Fraction(17 * 3, 2048) * (20 + Fraction(6, 4)) < 1
    assert 2 * 16384**2 == 2**29
    H = 2**30
    assert 2048 * H * (1 + H) < 2**235 == 2**25 * H**7
    assert 2 * (2**235 * 2**29) == 2**265
    assert 2**235 * 2**29 == 2**264
    s, e = 2**266, 2**264
    assert 2 * (6 * s + 3 * e) + 2 * e * (3 + 5) + 1 == 70 * 2**264 + 1 < 2**271
    assert 2 * e + s < 2**271
    assert 2 * e * s == 2**531
    assert 2 * 2**271 + 1 < 2**274
    assert 3 < 2**2 and 30 < 2**5
    assert Fraction(9 * 6, 1) / (1 - Fraction(2, 6)) ** 2 == Fraction(243, 2)
    assert 4 / (1 - Fraction(1, 6)) ** 2 == Fraction(144, 25)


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


def point(kind, D, f, g, w, U, seed):
    N = 17
    L = N * D
    F, G = N * f, N * g
    triple = kind == 3
    offsets = (0, U, U + F, U + G) if triple else (0, F, U, U + G)
    assert w in (8, 9) and U % 17 == 1

    def val(x, i):
        d, j = divmod(i, L)
        return sqpow(x[j], d)

    def put(x, i, y):
        d, j = divmod(i, L)
        x[j] = sqpow(y, -d)

    Z = [powers[((i + seed) ** 3 + 173 * seed * i) % M] for i in range(L)]
    W = [
        powers[((seed + 2 * i) ** 2 + 110 * i + 1) % M] if i % N == w else 0
        for i in range(L)
    ]

    def ratio(u, E):
        if u % N == 0:
            return powers[-sum(logs[val(Z, u + t)] for t in E if t) % M]
        x = [val(W, u + t) for t in E]
        z = [val(Z, u + t) for t in E]
        p = 1 ^ product([1 ^ t for t in x])
        q = product(z) ^ product([s ^ t for s, t in zip(z, x)])
        if not p or not q:
            return 0
        return powers[(logs[p] - logs[q]) % M]

    for c in (0, w):
        sites = range(c, L, N)
        if triple:
            for u in sites:
                t = ratio(u, (0, F, G))
                if not t:
                    return False
                put(Z, u + U, 1)
                put(Z, u - U, t)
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
        label = i % N
        weight = (r - label) * U if label <= r else U * int(triple and label == w)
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
    for D in (1, 2, 3, 4, 5, 6):
        for f, g in combinations_with_replacement((1, 2, 3, 4, 6), 2):
            for kind in (2, 3) if f < g else (2,):
                for w in (8, 9):
                    U = 1 + (17 * D if w == 8 else 0)
                    assert any(point(kind, D, f, g, w, U, s) for s in range(1, 20)), (
                        kind,
                        D,
                        f,
                        g,
                        w,
                    )
                    total += 1
    print("Verified full rank at", total, "intersection points.")


if __name__ == "__main__":
    constants()
    torsion()
    betti()
    jacobians()
