#!/usr/bin/env python3
"""Independent arithmetic checks of the reversed-path density bounds."""

from csv import reader
from fractions import Fraction
from itertools import product
from math import factorial, gcd
from pathlib import Path


if not __debug__:
    raise SystemExit("Assertions must be enabled. Run without -O.")
HERE = Path(__file__).resolve().parent


def degree(ell, u, a, b):
    q = 1 << u
    h = q * a ** ell
    return ((2 * b) ** ell - 2 * b ** ell
            + 2 * max(b ** ell - h, 0) + max(h - (b + 1) ** ell, 0))


def profiles(a, b, length):
    """Keep every step pattern. Solve from the tame end and propagate eta."""
    d = (b + 1) & -(b + 1)
    c = (a - 1) & -(a - 1)
    profiles = []
    for i in range(length + 1):
        row = []
        if a > b:
            for steps in product((0, 1), repeat=i):
                x = s = b ** sum(steps)
                eta = x
                for inc in steps:
                    t = s * (a - 1) // b if inc else s
                    eta += t - s + min(c * s, t) - min(s, d * t)
                    s = t
                assert eta >= s
                row.append((x, s, 0))
        else:
            y = t = a ** i
            eta = t
            for _ in range(i):
                s = t * (b + 1) // a
                eta += s - t - min(c * s, t) + min(s, d * t)
                t = s
            row.append((t, y, eta - t))
        assert sum(r[0] for r in row) == (b + 1) ** i
        assert sum(r[1] for r in row) == a ** i
        profiles.append(row)
    return profiles


def setting(ell, u, a, b, rows):
    q, length = 1 << u, ell - 1
    p, v = 2 * b, b + 1
    d, g = v & -v, gcd(a, b)
    D, X, G = a ** length, v ** length, b ** length
    P, z = p ** length, q * D
    poles = 0
    margin = 0
    excess = 0
    one = 0
    k0 = k1 = t1 = 0
    for i, row in enumerate(rows):
        full = i == length
        if not full:
            binary = p ** (length - i) * b ** (i + 1)
            poles += binary
            margin += binary
            if i == 0:
                margin += p ** length + (b - 1) * p ** (length - 1)
        else:
            value = q * a ** (i + 1) - b ** (i + 1)
            assert value
            poles += 2 * max(0, -value)
            margin -= 2 * min(value, b ** i)
            one += 2 * max(0, min(value, b ** i))
        for x, y, eta in row:
            assert eta >= 0
            count = 1 if full else (b - 1) * p ** (length - 1 - i)
            special = 1 if full else g - 1 if i + 1 == length else 0
            correction = q * (a - b) if q == d and x == y and a > b else 0
            k0 += count * eta
            k1 += special * (min(q * y, d * x) + correction)
            t1 += special * min(q * y, x)
            base = b * x - (a * q * y if full else 0)
            # Ordinary and special places, separately from the K sums.
            for multiplicity, bracket in ((count - special, False), (special, True)):
                if not multiplicity:
                    continue
                order = base
                differential = base + eta
                if bracket:
                    order += min(q * y, x)
                    differential += min(q * y, d * x) + correction
                assert order and differential >= order
                poles += multiplicity * max(0, -order)
                excess += multiplicity * (differential - order)
                margin -= multiplicity * differential
    exception = 0
    if v == d * a:
        # Remove the shared poles and the full binary zeros first.
        exception = d * (P - X) + max(z, d * X) - 2 * min(z, d * G)
        assert exception >= 0
        one += exception
        margin -= exception
    h = min(a * z - b * G, G)
    assert poles == degree(ell, u, a, b)
    assert poles % 2 == 0 and poles // 2 >= 3 * b ** 3 > 1 + (min(q, d) - 1) ** 2
    assert margin == (b * (P - 2 * G) + P + (b - 1) * p ** (length - 1)
                      + a * z - k0 - k1 - 2 * h - exception)
    assert excess == k0 + k1 - t1
    assert one == 2 * max(h, 0) + exception
    assert margin > max(one, 2 * excess)
    return poles // 2


def certificates():
    seen = set()
    with (HERE / "bounds.csv").open(newline="") as source:
        records = reader(source)
        assert next(records) == ["ell", "u", "A", "B", "letters", "n390", "n317", "n316061"]
        for row in records:
            ell, u, a, b, letters, n3, n5, n9 = map(int, row)
            assert min(a, b, ell) >= 3 and a & b & 1 and u > 0 and gcd(ell, u) == 1
            assert (ell, u, a, b) not in seen
            seen.add((ell, u, a, b))
            assert setting(ell, u, a, b, profiles(a, b, ell - 1)) == letters
            # Rebuild the cited per-moment estimate with its original factors.
            H = a + b
            T = 2 * H + 1
            total = 1 + (b + 1) ** ell + (1 << u) * a ** ell
            for j in range(1, 10):
                bound = (2 * T) ** ell * 3 ** ((2 * j - 1) * (ell + 2 * u))
                bound *= (2 * H) ** (2 * ell * (j - 1)) * (2 * T) ** (j * ell)
                total += ell + 1 + bound
                if j in (3, 5, 9):
                    factor, n = {3: (9, n3), 5: (1500, n5), 9: (10 ** 6, n9)}[j]
                    assert 1 << (n - 1) <= factor ** 2 * total ** 2 < 1 << n
            print(f"ell={ell:2} u={u} A={a:2} B={b:2} N={letters} thresholds={n3},{n5},{n9}")
    assert len(seen) == 12


def parity():
    cumulative = 0
    for j in range(1, 10):
        cumulative += Fraction((-1) ** (j + 1), 2 * factorial(j))
        if j == 3:
            assert cumulative == Fraction(1, 3)
            assert cumulative + Fraction(1, 18) < Fraction(39, 100)
        if j == 5:
            assert cumulative == Fraction(19, 60)
            assert cumulative + Fraction(1, 3000) == Fraction(317, 1000)
    assert cumulative == Fraction(28673, 90720)
    assert cumulative + Fraction(1, 2 * 10 ** 6) < Fraction(316061, 10 ** 6)


def grid():
    count = 0
    for a in range(3, 32, 2):
        for b in range(3, 32, 2):
            rows = profiles(a, b, 9)
            for ell in range(3, 11):
                for u in range(1, 6):
                    if gcd(ell, u) == 1:
                        setting(ell, u, a, b, rows[:ell])
                        count += 1
    print(f"{count:,} path settings verified")


if __name__ == "__main__":
    parity()
    certificates()
    grid()
