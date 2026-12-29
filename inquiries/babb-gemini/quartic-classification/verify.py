"""Independent exact checks for the compression and prime transfer paper."""

from fractions import Fraction as F
from itertools import combinations, product
from math import comb, gcd, isqrt, prod

if not __debug__:
    raise SystemExit("Run Python with assertions enabled.")

# Prime cut, degree threshold, reciprocal t and rational cost coefficients.
ROWS = [
    (7687, 7687, 20, 121178, 42961),
    (157, 24649, 156, 177780, 40372),
    (151, 29359, 191, 183552, 40303),
    (149, 31910, 212, 186532, 40273),
    (139, 59796, 428, 206664, 40135),
    (137, 73379, 530, 212806, 40109),
    (131, 234984, 1804, 248071, 40032),
]


def geometry():
    for cut, n, k, a, length in ROWS:
        A, L = F(a, 10000), F(length, 10000)
        # B^2 is bounded by (3 k^2/(k-2))^(2e) (4 k^2/(k-1)^2)^(2s).
        assert (3 * k * k) ** 20000 < ((k - 2) ** 20000 << a)
        assert (4 * k * k) ** 20000 < ((k - 1) ** 40000 << length)
        endpoint = max(0, 1 - A * cut / n)
        # Volume in units of 16 times the determinant.
        assert F(n, 8) / A / L**3 * (1 - endpoint**4) > 1
        if cut == n:
            assert endpoint == 0 and n - 1 <= 8 * A * L**3 < n
        else:
            assert 0 < endpoint < 1
            assert A * cut * sum(endpoint**j for j in range(4)) == n * (1 - endpoint**4)
    assert 157**2 == 24649
    assert 24649 > 14 * 156
    primes = [i for i in range(2, 157) if all(i % j for j in range(2, isqrt(i) + 1))]
    assert max(primes) == 151
    print(
        "Seven volume inequalities, fourteen power comparisons and prime-index cut verified."
    )


def betti():
    cases = 0
    for e, s in product(range(1, 32), [3, 4, 5, 7, 11, 14, 18, 24, 33, 50, 81, 123]):
        # Coefficients from the logarithmic derivative of the denominator.
        h = [1]
        for j in range(1, e + 1):
            num = sum((2 * s + e * 2**r) * h[j - r] for r in range(1, j + 1))
            assert num % j == 0
            h.append(num // j)
        B = 4**s * 3**e * sum(h[e % 2 :: 2])
        # Original affine formula before the shift and parity cancellation.
        degrees = [2] * (2 * s) + [3] * e
        raw = [1] + [0] * e
        for degree in degrees:
            for i in range(1, e + 1):
                raw[i] += degree * raw[i - 1]
        bound = 0
        for j in range(e + 1):
            coeff = sum(
                (-1) ** i * comb(len(degrees) + j, i) * raw[j - i] for i in range(j + 1)
            )
            bound += prod(degrees) * coeff - (j > 0) * (-1) ** j
        assert B + e % 2 == bound
        n = (B * B).bit_length()
        assert (1 << (n - 1)) <= B**2 < 1 << n
        for _, _, _, a, length in ROWS:
            assert (a * e + length * s) // 10000 + 1 >= n
        cases += 1
    print(f"{cases} raw and shifted Betti values and their cutoffs agree.")


def determinant(M):
    mat = [list(map(F, row)) for row in M]
    det = F(1)
    for i, row in enumerate(mat):
        if not row[i]:
            for h in range(i + 1, len(M)):
                if mat[h][i]:
                    mat[h], mat[i] = mat[i], mat[h]
                    row = mat[i]
                    det = -det
                    break
        assert row[i]
        det *= row[i]
        for other in mat[i + 1 :]:
            scale = other[i] / row[i]
            for j in range(i, len(M)):
                other[j] -= scale * row[j]
    assert det.denominator == 1
    return abs(int(det))


def transfer():
    tests = 0
    for e in range(1, 9):
        for u in combinations(range(1, 10), 3):
            M = [[0] * e for _ in range(e)]
            for i in range(e):
                for a in u:
                    k, j = divmod(i + a, e)
                    M[i][j] += 2**k
            det = determinant(M)
            N = max(e, u[-1], det) + 1
            while any(N % k == 0 for k in range(2, isqrt(N) + 1)):
                N += 1
            assert gcd(det, pow(2, N, det) - 1) == 1
            # At small primes also check all row exponents on a cyclic group.
            if N < 64:
                modulus = (1 << N) - 1
                b = pow(e, -1, N)
                char = [1 << (i * b % N) for i in range(e)]
                val = sum(1 << (a * b % N) for a in u)
                assert gcd(val, modulus) == 1
                for i, row in enumerate(M):
                    assert (
                        sum(r * v for r, v in zip(row, char)) - val * char[i]
                    ) % modulus == 0
            tests += 1
    print(f"{tests} auxiliary-prime torsion checks passed.")


def reduce_labels(labels, r):
    mask = 0
    for pos in labels:
        bit = 1 << (pos % r)
        while mask & bit:
            mask ^= bit
            bit = 1 if bit == (1 << (r - 1)) else bit << 1
        mask |= bit
    assert mask == (sum(1 << (a % r) for a in labels) - 1) % ((1 << r) - 1) + 1
    return {i for i in range(r) if mask >> i & 1}


def project():
    cases = ties = norm = 0
    for n in range(8, 31):
        for h in range(1, n):
            g = gcd(n, h)
            e = h // g
            r = n // g
            assert gcd(e, r) == 1
            inv = pow(e, -1, r)
            for support in combinations(range(1, n), 3):
                labels = (0, *support)
                reps = [((i * h + n // 2) % n) - n // 2 for i in labels]
                assert all(x % g == 0 for x in reps)
                minimum = min(reps) // g
                u = sorted(x // g - minimum for x in reps)
                assert len(set(u)) == len({i % r for i in labels})
                cases += 1
                if len(set(u)) != 4:
                    assert 1 <= len(reduce_labels(labels, r)) <= 3
                    ties += 1
                    continue
                scale = gcd(e, *u)
                norm += int(scale > 1)
                pos = {
                    (x // scale * pow(e // scale, -1, r) + minimum * inv) % r for x in u
                }
                assert pos == {i % r for i in labels}
                assert gcd(e // scale, *(x // scale for x in u)) == 1
    print(f"{cases} signed projections, {ties} ties, {norm} nontrivial normalizations.")


if __name__ == "__main__":
    geometry()
    betti()
    transfer()
    project()
