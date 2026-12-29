"""Exact independent arithmetic checks for rough.tex. Run with assertions."""

from fractions import Fraction as F
from itertools import combinations
from math import gcd

if not __debug__:
    raise SystemExit("Assertions are required. Run without -O.")


def arithmetic():
    # Lower bounds for the parentheses after scaling by M^2/pi^2.
    # For a uniform check use the minimum M throughout the decreasing errors.
    m = 1024
    assert F(1, 2) - F(10, 3 * m**2) > F(1, 4)
    assert 1 - F(10, 3 * m) > F(1, 2)
    assert m * m - m - 1 > 0  # M(2M+1) - (M+1)^2
    assert 2 * 25 < m * m
    P = 2**1024
    assert 5 * 16384**7 < P
    assert 5 * (2**235) ** 4 < P
    H = 2 * (2 * 16384**2)
    assert H == 2**30
    assert max(80 * H, 24 * H**4, 100 * H**2, 17) < 2**125
    T = 2**25 * H**7
    assert T == 2**235 > 2048 * H * (1 + H)
    D, U = T * (H // 2), 2 * (H // 2 + H // 2) * T
    assert D == 2**264 and U == 2**266 and U + 5 * D < P


def ramanujan():
    # Derive the Mobius function by summing over proper divisors.
    # Compute the sum at every frequency by grouping primitive N-th
    # roots into orbits after raising them to the given power.
    top = 320
    divisors = [[] for _ in range(top + 1)]
    mu = [0] * (top + 1)
    for i in range(1, top + 1):
        for j in range(i, top + 1, i):
            divisors[j].append(i)
        mu[i] = int(i == 1) - sum(mu[d] for d in divisors[i][:-1])
    units = [[i for i in range(n) if gcd(i, n) == 1] for n in range(top + 1)]
    count = 0
    for n in range(1, top + 1):
        assert 2 * len(units[n]) ** 2 >= n
        collapsed = {}
        for d in divisors[n]:
            residues = [0] * d
            for k in units[n]:
                residues[k % d] += 1
            quotient, r = divmod(len(units[n]), len(units[d]))
            assert r == 0 and all(
                c == quotient * int(gcd(j, d) == 1) for j, c in enumerate(residues)
            )
            collapsed[d] = F(mu[d], len(units[d]))
        for k in range(n):
            g = gcd(k, n)
            # Inclusion-exclusion of all roots, using geometric sums.
            total = sum(u * mu[n // u] for u in divisors[g])
            assert F(total, len(units[n])) == collapsed[n // g]
            count += 1
    print("Checked", count, "normalized Ramanujan sums and all unit projections.")


def dyadic():
    # b=(1,t), n=t^2. For |v_i|<=M^11<t the integer
    # v_0 + tv_1 is nonzero and strictly between -n,n off zero.
    # Produce a unit with independent approximations of two digits.
    count = 0
    for M in (1024, 16384, 2**30 + 1, 2**117, 2**235):
        t = 2 ** ((M**11).bit_length() + 2)
        n = t * t
        assert M**11 < t and (1 + t) * M**11 < n
        for i in range(11):
            for j in range(13):
                x, y = F(i, 11), F(j, 13)
                k = int(t * x) * t + (int(t * y) | 1)
                assert gcd(k, n) == 1
                assert abs(F(k, n) - x) < F(1, M)
                assert abs(F(k * t % n, n) - y) < F(1, M)
                count += 1
    print("Constructed", count, "unit approximants in composite degrees.")


def canonical(v, m):
    return min(tuple(sorted((z - x) % m for z in v)) for x in v)


def reductions():
    # Check the lifting argument at smaller coefficient heights by an
    # exhaustive translation test on both a square and a mixed product.
    count = hits = 0
    for a, b, c in combinations(range(1, 19), 3):
        for e in range(1, 8):
            for m, n in ((49, 49 * 7), (55, 55 * 11), (53, 53 * 53)):
                if gcd(e, n) > 1:
                    continue
                if c + 5 * e >= m:
                    continue
                high = [u * pow(e, -1, n) % n for u in (0, a, b, c)]
                low = [u % m for u in high]
                assert len(set(low)) == 4
                reference = (a, b, c) == (3 * e, 4 * e, 5 * e)
                for v, mod in ((high, n), (low, m)):
                    assert (
                        canonical(v, mod) == canonical([0, 3, 4, 5], mod)
                    ) == reference
                count += 1
                hits += int(reference)
    assert hits
    print("Checked", count, "subfield reductions with", hits, "Kasami matches.")


if __name__ == "__main__":
    arithmetic()
    ramanujan()
    dyadic()
    reductions()
