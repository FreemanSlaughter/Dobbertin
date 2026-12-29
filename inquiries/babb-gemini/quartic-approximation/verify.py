"""Finite inequalities and progression-cover tests, using exact arithmetic."""

from fractions import Fraction as F
from functools import cache
from math import gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Assertions must be enabled.")

PRIMES = [p for p in range(2, 301) if all(p % j for j in range(2, isqrt(p) + 1))]


def uncovered(K, k):
    """Allow k primes, each forbidding a residue, with unlimited choice of prime."""
    masks = [
        tuple(sum(1 << i for i in range(j, K, p)) for j in range(p))
        for p in PRIMES
        if p < K
    ]

    @cache
    def cover(remaining, start, budget):
        n = remaining.bit_count()
        if n <= budget:
            return True
        if budget == 0 or start >= len(masks):
            return False
        upper = sorted(
            (max((r & remaining).bit_count() for r in cls) for cls in masks[start:]),
            reverse=True,
        )
        if sum((upper + [1] * budget)[:budget]) < n:
            return False
        if cover(remaining, start + 1, budget):
            return True
        for deleted in masks[start]:
            overlap = remaining & deleted
            if overlap.bit_count() >= 2 and cover(
                remaining ^ overlap, start + 1, budget - 1
            ):
                return True
        return False

    assert not cover((1 << K) - 1, 0, k)
    states = cover.cache_info().currsize
    cover.cache_clear()
    return states


def sieve():
    stats = [(K, k, uncovered(K, k)) for K, k in [(34, 8), (46, 10), (300, 13)]]
    a, b, c, d = (prod(PRIMES[:i]) for i in [9, 11, 14, 15])
    assert a == 223092870
    assert b == 200560490130
    assert c == 13082761331670030 and d // c == 47
    assert 30000 * prod(q - 1 for q in PRIMES[1:14]) > prod(PRIMES[1:14]) * 2**13
    assert 60000 * prod(q - 1 for q in PRIMES[1:15]) > prod(PRIMES[1:15]) * 2**14
    assert 3 * (47 - 1) > 2 * 47 and 3**2 < 47
    print("Lengths, budgets, checked states", stats)


def constants():
    a = F(1, 5)
    assert 4 * a * (2 - a) / 2 == F(18, 25) and 4 / F(18, 25) == F(50, 9)
    assert F(24, 5) * (4 * a + 1 - a) == F(192, 25)
    assert (F(192, 25) * a) ** -1 == F(125, 192)
    assert F(16, 7) ** 5 < 2**6
    assert 18 + F(12, 5 * 3) < F(96, 5) and 14 + F(24, 5) < F(96, 5)
    threshold = 3200000000
    assert (F(192, 25) * 127) ** 2 * F(50, 9) * threshold < 223092870**2
    assert threshold < 15 * 223092870
    cases = 0
    for K, m0 in (
        (34, 1920000000),
        (46, 3200000000),
        (300, 200000000000),
        (60000, 13082761331670030),
    ):
        maximum = F(0)
        for p in range(3, 128):
            for B in (F(50, 9), F(125, 192 * p)):
                # Square the expression at T^2=m B before dividing by m.
                test = p * p * (24 + F(96, 25) * K * B) ** 2 / B
                assert test == p * p * (
                    576 / B + F(4608, 25) * K + (F(96, 25) * K) ** 2 * B
                )
                assert test < m0
                maximum = max(maximum, test)
                cases += 1
            assert p * (F(24, 25 * p) + F(96 * K, 25) * (25 * p) / m0) < 1
            assert 2400 * K * p**2 < m0
            maximum = max(maximum, 2400 * K * p * p)
            cases += 1
        print(K, "largest required lower bound", maximum)
    print(cases, "strict endpoint comparisons passed.")


def psi(x, y):
    return F(24, 5) * (4 * abs(x) + max(abs(x), abs(y)))


def bezout(a, b):
    x, y, z, w = 1, 0, 0, 1
    while b:
        q, r = divmod(a, b)
        a, b = b, r
        x, y = y, x - q * y
        z, w = w, z - q * w
    assert abs(a) == 1
    return a * x, a * z


def lattice(m, t):
    # Find the actual minimum by enumerating all possible positive abscissas.
    def points():
        for x in range(1, isqrt(50 * m // 9) // 5 + 1):
            y = t * x % m
            if 2 * y > m:
                y -= m
            yield max(5 * x, x + abs(y)), x, y

    T, x, y = min(points())
    assert 9 * T * T <= 50 * m
    assert psi(x, y) <= F(192, 25) * T
    # x*z - ((y-t*x)/m)*w = 1, then det(v,w0)=m.
    z, neg = bezout(x, (y - t * x) // m)
    w = -neg
    v = m * z + t * w
    assert x * v - y * w == m
    assert gcd(x, w) == 1
    if 5 * x == T:
        a, b = 0, F(m, x)
    else:
        a, b = F(-m if y > 0 else m, T), F(m, T)
    assert x * b - y * a == m and psi(a, b) == F(24 * m, T)
    alpha = F(a - w, x)
    assert b == v + alpha * y
    j = alpha.numerator // alpha.denominator
    # For this sample all moduli have at most eight prime factors.
    j0 = j - 16
    j = next(i for i in range(j0, j0 + 34) if gcd(w + i * x, m) == 1)
    lft, r = w + j * x, v + j * y
    assert abs(j - alpha) <= 17 and (t * lft - r) % m == 0
    assert psi(lft, r) <= F(24 * m, T) + 17 * psi(x, y)
    return (x, y), (lft, r)


def sample():
    count = 0
    for m in range(16, 194):
        for t in range(m):
            lattice(m, t)
            count += 1
    # Both horizontal and nonhorizontal short vectors, near the first cutoff.
    tested = 0
    for m in (1920000000, 1920000001, 1920000003, 2000000000):
        rest = m
        factors = set()
        for d in range(2, isqrt(m) + 1):
            while rest % d == 0:
                factors.add(d)
                rest //= d
        if rest > 1:
            factors.add(rest)
        assert len(factors) <= 8
        for t in (
            1,
            m // 2 + 1,
            m // 5 - 2,
            m // 636,
            m // 640,
            m // 1000,
            m // 1000 + 3,
            m - 3,
        ):
            if m // gcd(m, t) <= 5 * 127:
                continue
            pairs = lattice(m, t)
            assert any(x * y and 127 * gcd(m, x) * psi(x, y) < m for x, y in pairs)
            tested += 1
    print(f"{count} small lattice tests and {tested} large-order relations.")


if __name__ == "__main__":
    sieve()
    constants()
    sample()
