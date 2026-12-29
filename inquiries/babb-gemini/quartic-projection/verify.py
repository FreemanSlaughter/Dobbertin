"""Exact arithmetic for the projection argument and uniform cutoff."""

from fractions import Fraction as F
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

N = 33_000_000
P = [p for p in range(2, 131) if all(p % i for i in range(2, isqrt(p) + 1))]


def H(p):
    return max(250000, 200 * p**3 + 1) if p <= 19 else 2000 * p


def small(p):
    m = H(p)
    assert m > 200 * p**3 and m >= 2200 * p * p
    # The section of the norm ball in the first quadrant has height 1-x.
    z = F(1, 5)
    area = 4 * (z - z * z / 2)
    assert area == F(18, 25)
    U = 4 / area
    assert U == F(50, 9)
    c = F(24, 5) * (1 + 3 * z)
    assert c == F(192, 25) and c * c * U * p * p < m
    assert (26 * p) ** 2 <= 2 * m
    assert (25 * p + 5) ** 2 < U * m
    # If D > 1 and D <=5p, the relation estimate forces T >= 26p.
    D = p
    while D <= 5 * p:
        assert m >= c * p * D * 26 * p
        D *= p
    assert D >= 7 * p
    # Test all endpoints, squaring the square-root endpoints.
    for B in [F(2), U]:
        assert F(p * p, m) * (576 / B + 48 * c + c * c * B) <= F(800, 2200) < 1
    assert F(24, 26) + c * 26 / 4400 < 1
    horiz = p * (F(24, 25 * p + 5) + F(24 * (25 * p + 5), 5 * m))
    assert horiz < F(999, 1000)
    return horiz


def large(p):
    m = H(p)
    assert 3 * p * p * 5 < m
    assert 8 * p * 13**2 < m
    assert 312 * p + F(4, 5) * m < m
    assert 13 < p
    # Work with every multiplier, using gaps on the circle instead of signs.
    radius = 0
    span = 0
    for beta in range(p):
        choices = []
        for a in range(1, p):
            b = (a * beta) % p
            x, y = sorted((a, b))
            r = max(min(a, p - a), min(b, p - b))
            s = p - max(x, y - x, p - y)
            choices.append((r, s))
        r = min(x for x, y in choices)
        s = min(y for x, y in choices)
        # Both optimal representatives lie in the centered half.
        assert min(x for x, y in choices[: p // 2]) == r
        assert min(y for x, y in choices[: p // 2]) == s
        assert 23 * r <= 4 * p and 23 * s <= 5 * p
        centered = [(a, (a * beta + p // 2) % p - p // 2) for a in range(1, p // 2 + 1)]
        assert min(max(0, a, b) - min(0, a, b) for a, b in centered) == s
        assert min(max(a, abs(b)) for a, b in centered) == r
        radius = max(r, radius)
        span = max(s, span)
    cases = 0
    for d in range(14, 6 * p + 1):
        # h=c+pj, picking d consecutive centered representatives.
        for c in range(-(p // 2), p // 2 + 1):
            if not c:
                continue
            lo = -((p * d + 2 * c) // (2 * p))
            hi = lo + d - 1
            assert 2 * max(abs(c + p * lo), abs(c + p * hi)) <= d * p
            assert max(abs(lo), abs(hi)) <= d
            cases += 1
        perturb = F(1, 6 * p + 1)
        length1 = F(radius, p) + F(1, 2 * d) + perturb
        length2 = max(F(span, p), F(span, 2 * p) + F(3, 2 * d) + perturb) + F(3 * p, m)
        assert max(length1, length2) < F(23, 100)
    return p, cases


def project_examples():
    rows = 0
    triples = 0
    for p in P[1:]:
        for m in (p * 55, p * p * 6, p * 7 * 11 + 1, 3 * 5 * 7 * 11 * 13, 2**9):
            for l in range(1, 301):
                d = gcd(l, m)
                while d % p == 0:
                    d //= p
                M = m // d
                h = gcd(l // d, M)
                assert h * d == gcd(l, m) and gcd(p, d) == 1
                for t in (0, 1, 2, 3, 11, m // 2, m - 1, p * M // 5 + 1):
                    r = (l * t + m // 2) % m - m // 2
                    assert r % d == 0 and (l // d * t - r // d) % M == 0
                    if r:
                        assert t % M and abs(r // d) < M
                    for A in (1, p - 1):
                        assert A * m % (p * M)
                        if M >= 6:
                            assert (
                                len({x % (p * M) for x in (0, A * m, 2 + t * m)}) == 3
                            )
                            triples += 1
                    rows += 1
    print("Signed subfield relations", rows, "distinct cubic triples", triples)


def compression():
    # Power and volume checks for the fixed paper's row at 131.
    a, l, T = 248071, 40032, 1804
    A, L = F(a, 10_000), F(l, 10_000)
    assert (3 * T * T) ** 20000 < (T - 2) ** 20000 * 2**a
    assert (4 * T * T) ** 20000 < (T - 1) ** 40000 * 2**l
    x = 234984
    assert x < N and 131 * A < x and x * (1 - (1 - 131 * A / x) ** 4) > 8 * A * L**3
    assert A * F(3, 2000) + L * F(23, 100) < 1


def ascent():
    steps = 0
    largest = 0
    maxima = {}
    for h in range(2, 131):
        q = h
        while q > 1:
            p = next(p for p in P if q % p == 0)
            if p == 2:
                assert N > 14 * q
            else:
                assert 63 * p < H(p) and q * H(p) <= N
                if p == 11:
                    assert q in (11, 121)
                if p >= 13:
                    assert q == p
                group = 7 if p <= 7 else 11 if p == 11 else 19 if p <= 19 else 127
                maxima[group] = max(maxima.get(group, (0, 0)), (q * H(p), q))
                largest = max(largest, q * H(p))
            q //= p
            steps += 1
    assert maxima == {
        7: (32250000, 129),
        11: (32210321, 121),
        19: (26064219, 19),
        127: (32258000, 127),
    }
    print(
        "Prime steps in all 129 factorizations",
        steps,
        "largest required degree",
        largest,
    )


if __name__ == "__main__":
    comparison = max((small(p), p) for p in P if 3 <= p <= 19)
    assert comparison == (F(9302073, 9317035), 11)
    print("Small indices passed. Largest horizontal endpoint", comparison)
    rows = [large(p) for p in P if p >= 23]
    print(
        "Large indices",
        len(rows),
        "ratios",
        sum(a for a, b in rows),
        "multiplier windows",
        sum(b for a, b in rows),
    )
    project_examples()
    compression()
    ascent()
