"""Exact checks for the all-degree cutoff and every carry case."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations_with_replacement
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Enable assertions.")

MIN = 250_000_000_000
BASE = 1_920_000_000
PRIMES = [p for p in range(2, 636) if all(p % i for i in range(2, isqrt(p) + 1))]
P = [p for p in PRIMES if 3 <= p < 131]


def bounds():
    assert max(P) == 127
    assert MIN >= 234984 and MIN > 130 * BASE
    # Recheck the precise nonunit projection row used in Lemma 2.
    a, b, t = 248071, 40032, 1804
    A, L = F(a, 10000), F(b, 10000)
    assert (3 * t * t) ** 20000 < ((t - 2) ** 20000 << a)
    assert (4 * t * t) ** 20000 < ((t - 1) ** 40000 << b)
    x = 234984
    assert 131 * A < x and x * (1 - (1 - 131 * A / x) ** 4) > 8 * A * L**3
    # Check every lift threshold in the proof, including the cubic restrictions.
    for p in P:
        assert BASE > max(24 * p, 39 * p, 15 * p, 58 * p, 33 * p, 63 * p)
        assert 3 * 56 ** (4 * p) < 1 << (24 * p + 1)
        assert 3 * 12 ** (4 * p) < 1 << (15 * p + 1)
        assert F(BASE, 5 * p) > 8 * 5 * p**2 and F(BASE, 5 * p) > 14
    assert F(BASE, 5 * 127) > 8 * 5 * 127**2
    print("Projection at 131, direct power inequalities and lift thresholds passed.")


def E(v):
    # Twice a label, represented as a*m+b modulo 2m with 2b_0=m-1.
    return (v[0] % 2, v[1])


def shifted(L, v):
    return sorted(E((a - v[0], b - v[1])) for a, b in L)


def splits():
    z, a, b, c, h = (0, 0), (0, 2), (0, 4), (0, 6), (1, -1)
    kasami = [z, b, c]
    welch = [z, a, h]
    # Slot to split and the expected labels, twice the original position.
    rows = [
        (kasami, z, [z, z, c, (0, 8)]),
        (kasami, b, [z, a, a, c]),
        (kasami, c, [z, b, b, b]),
        (welch, z, [z, z, (1, 1), b]),
        (welch, a, [z, z, z, h]),
        (welch, h, [z, z, (1, 3), (1, 5)]),
    ]
    for low, slot, target in rows:
        assert slot in low
        prev = E((slot[0], slot[1] - 2))
        labels = [j for j in low if j != slot] + [prev, prev]
        assert any(shifted(labels, v) == sorted(target) for v in labels)
        for m in range(5, 105, 2):

            def actual(values, m=m):
                nums = [(u * m + v) % (2 * m) for u, v in values]
                assert all(i % 2 == 0 for i in nums)
                return sum(1 << (i // 2) for i in nums) % ((1 << m) - 1)

            assert actual(labels) == actual(low)
    print("All six symbolic reverse carries and 300 direct exponent tests passed.")


def two_carries():
    checked = 0
    for m in range(3, 36):
        # Translate to put a first pair at zero. Retain multiplicities.
        for a, b in combinations_with_replacement(range(m), 2):
            labels = [1, a, b]
            if len(set(labels)) == 3:
                continue
            j = next(x for x in labels if labels.count(x) >= 2)
            labels.remove(j)
            labels.remove(j)
            labels.append((j + 1) % m)
            if len(set(labels)) == 1:
                continue
            assert a == b or 1 in (a, b)
            assert (2 + (1 << a) + (1 << b) - sum(1 << u for u in labels)) % (
                (1 << m) - 1
            ) == 0
            checked += 1
    print(f"{checked} instances with two cyclic carries.")


def order_reduction():
    cells = Counter()
    grids = set()
    scale_tests = 0
    for p in P:
        units = set(range(1, p))
        for g in range(1, 5 * p + 1):
            assert p * g <= 5 * 127**2
            if g % p == 0:
                h = g
                Q = 1
                while h % p == 0:
                    h //= p
                    Q *= p
                assert g == Q * h and (Q == p or (p in (3, 5) and Q == p * p))
                # With N=pQ the scaled labels depend on k only through k mod p.
                for k in units:
                    scale = pow(k, -1, p * Q)
                    assert (k * scale) % (p * Q) == 1
                    assert (scale * g) % Q == 0
                    assert pow(h * scale, p - 1, p) == 1
                    assert {(A * h * scale) % p for A in units} == units
                    assert ((scale + p) * g) % (p * Q) == scale * g % (p * Q)
                    scale_tests += 1
                cells["p-divisible"] += 1
                continue
            assert {(i * g) % p for i in units} == units
            if g == 1:
                cells["order-one"] += 1
                continue
            for q in PRIMES:
                if g % q == 0:
                    assert q != p and gcd(g // q, p) == 1
                    if q == 2:
                        cells["quadratic"] += 1
                    else:
                        u, v = sorted((p, q))
                        assert u <= 151 and v <= max(151, 5 * u)
                        grids.add((p, q))
                        cells["two odd primes"] += 1
    print("Order reduction", dict(cells), scale_tests, "unit scalings")
    return grids


def rectangular(grids):
    pairs = 0
    for p, q in sorted(grids):
        N = p * q
        # Every nonzero order-p element is a multiple of q, and conversely.
        left = [(q * i, q * pow(q * i, -1, p)) for i in range(1, p)]
        right = [(p * j, p * pow(p * j, -1, q)) for j in range(1, q)]
        for a, x in left:
            for b, y in right:
                scale = (x + y) % N
                assert (scale * a) % N == q and (scale * b) % N == p
                pairs += 1
    print(f"{len(grids)} ordered prime rectangles, {pairs} CRT unit tests.")


def tied_projection():
    checks = 0
    for p in P:
        for a in range(1, p):
            for v in (0, a):
                for b in range(p):
                    # Change the origin to the coinciding low position.
                    s = (a - 2 * v) % p
                    c = (b - v) % p
                    assert sorted(((-v) % p, (a - v) % p, (v - v) % p)) == [0, 0, s]
                    assert s
                    if c:
                        m = 11  # test the projection, including m=p
                        labels = [1, s * m, 1 + c * m]
                        assert (
                            len(set(labels)) == 3 and len({i % m for i in labels}) == 2
                        )
                        assert ((p * m - 1) // 2) % m == (m - 1) // 2
                    checks += 1
    print(f"{checks} coincident low-label tests.")


if __name__ == "__main__":
    bounds()
    splits()
    two_carries()
    tied_projection()
    rectangular(order_reduction())
