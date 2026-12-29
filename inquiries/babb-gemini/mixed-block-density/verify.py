#!/usr/bin/env python3
"""Check mixed-sign degree bounds, bivariate local expansions and short paths.

No imports from generate.py and no third-party dependencies.
"""

from csv import DictReader
from fractions import Fraction
from math import comb, gcd
from pathlib import Path


if not __debug__:
    raise SystemExit("Run Python with assertions enabled, without -O.")
HERE = Path(__file__).resolve().parent


def lowbit(a):
    return a & -a


def binomial(x, n):
    y = Fraction(1)
    for i in range(n):
        y *= (x - i) / (i + 1)
    return y


def polynomial(length, sign, b):
    a = 2 * b + (1 if sign == "+" else -1)
    g, v, p = b ** length, b + 1, (2 * b) ** length
    s = (p - a ** length) / (2 * b - a)
    if sign == "-":
        return (2 * (b * (p - 2 * g) - 2 * b * v ** (length - 1)
                     - b * (b - 1)) + p - (4 * b - 2) * s)
    return (2 * (b * (p - 2 * g) - v ** length - p) + (a - 5) * a ** length
            + 2 * p - (4 * b - 2) * s - 2 * (b - 1) * a ** (length - 1)
            - 2 * b * (b + 1) + 4 * g)


def check_table():
    text = (HERE / "small.tex").read_text(encoding="utf-8")
    with (HERE / "bounds.csv").open(newline="") as source:
        rows = list(DictReader(source))
    expected = {(2, "-", 5), (2, "+", 3), (3, "-", 3), (3, "+", 3)}
    for row in rows:
        length, sign, base = int(row["length"]), row["sign"], int(row["base"])
        expected.remove((length, sign, base))
        c = [int(row["c" + str(i)]) for i in range(5)]
        assert c[0] > 16 and min(c) >= 0
        entry = "&".join(map(str, (length, "W_" + sign, base, *c)))
        assert text.count(entry + r"\\") == 1
        # Two polynomials of degree at most four agree at five distinct points.
        for t in (-9, -2, 1, 4, 13):
            x = Fraction(t, 7)
            value = sum(v * binomial(x, i) for i, v in enumerate(c))
            assert value == polynomial(length, sign, base + x)
    assert not expected
    print("4 polynomial identities and their LaTeX entries verified")


def profiles(a, b, length):
    """Return multiplicity, aggregate first and last orders, logarithmic errors.

    Combine equal/increasing patterns by their number of increasing steps.
    Compute errors directly from the chain rule in the proof.
    """
    c, d = lowbit(a - 1), lowbit(b + 1)
    out = []
    for j in (range(length + 1) if a > b else [length]):
        count = comb(length, j)
        p, h = (a - 1, b) if a > b else (a, b + 1)
        left, right = h ** j, p ** j
        shift = 0
        for i in range(j):
            x = p ** i * h ** (j - i)
            y = p ** (i + 1) * h ** (j - i - 1)
            shift += min(c * x, y) - min(x, d * y)
        first, last = max(0, -shift), max(0, shift)
        assert first <= max(left - right, 0)
        assert last <= max(right - left, 0)
        out.append((count, left, right, first, last))
    assert sum(n * x for n, x, _, _, _ in out) == (b + 1) ** length
    assert sum(n * y for n, _, y, _, _ in out) == a ** length
    return out


def direct(a, b, length, q, positive, paths):
    """Lower bound from local orders, retaining P places and discarding extras."""
    c, d = lowbit(a - 1), lowbit(b + 1)
    u = 2 * b
    Q, R = (1, q) if positive else (q, 1)
    common = gcd(a - 1, b) if positive else gcd(a, b)
    tie = q == (c if positive else d)
    result = u ** length
    for i, strata in enumerate(paths):
        partial = i != length
        # Both binary limits, using the minimum in the full binary case.
        if partial:
            result += u ** (length - i) * (b * R * b ** i - positive * a ** i)
        else:
            result -= 2 * min(a * Q * a ** i - b * R * b ** i,
                              a ** i if positive else b ** i)
        for n, x, y, first, last in strata:
            bracket = min(c * y, R * x) if positive else min(Q * y, d * x)
            if x == y and i > 0 and tie:
                bracket += q * (a - b)
            if partial:
                order = b * R * x + (y + last if positive else first)
                result -= n * order * (b - 1) * u ** (length - 1 - i)
                if i == length - 1:
                    result -= n * bracket * (common - 1)
            else:
                result -= n * (b * R * x - a * Q * y + bracket
                               + (last if positive else first))
    if positive and a - 1 == c * b:
        result -= c * a ** length + q * u ** length - 4 * b ** length
    if not positive and b + 1 == d * a:
        result -= q * a ** length + d * u ** length
    return result


def check_grid():
    total = long = 0
    for a in range(3, 32, 2):
        for b in range(3, 32, 2):
            u, v = 2 * b, b + 1
            c, d = lowbit(a - 1), lowbit(b + 1)
            r, g = gcd(a - 1, b), gcd(a, b)
            profiles_by_length = [profiles(a, b, i) for i in range(10)]
            for length in range(2, 10):
                paths = profiles_by_length[:length + 1]
                p, h, D = u ** length, b ** length, a ** length
                s = (p - D) // (u - a)
                for power in range(1, 6):
                    if gcd(length + 1, power) != 1:
                        continue
                    q = 1 << power
                    total += 2
                    rev = b * p - 2 * (b + 1) * h
                    rev += q * ((a - 1) * D - (g - 1) * a ** (length - 1)
                                - g * max(0, a - b))
                    if b + 1 == d * a:
                        rev -= q * D + d * p
                    assert direct(a, b, length, q, False, paths) >= rev >= 9 * q
                    pos = b * q * (p - 2 * h) + (a - 3) * D - q * v ** length
                    pos += p - (4 * b - 2) * s
                    pos -= (r - 1) * min(c * a ** (length - 1), q * v ** (length - 1))
                    pos -= (q == c) * q * r * max(a - b, 0)
                    if a - 1 == c * b:
                        pos -= c * D + q * p
                    if a == u + 1:
                        pos += p + 4 * h
                    assert direct(a, b, length, q, True, paths) >= pos
                    j = min(c, q)
                    if j == 2 and length >= 4:
                        long += 1
                        gonality = 1
                        edge_count = (a - 1) * b - min(a - 1, c * b)
                        for i in range(length - 1):
                            gonality = min(a * gonality,
                                           Fraction(u ** i * edge_count, 2 * (a - 1)))
                        assert gonality >= 9
                    else:
                        assert pos > 4 * max(4, j + 1)
                    if (a, b, length, q) in ((3, 3, 2, 2), (5, 3, 2, 2)):
                        assert pos == {3: 22, 5: 52}[a]
    print(f"{total:,} signed settings checked, including {long:,} gonality tests")


# GF(64) with X^6 + X + 1. The nonzero powers of X exhaust all 63 residues.
def tables():
    powers, logs = [], [0] * 64
    value = 1
    for i in range(63):
        powers.append(value)
        logs[value] = i
        value <<= 1
        if value >= 64:
            value ^= 67
    assert value == 1 and sorted(powers) == list(range(1, 64))
    return powers, logs


POW, LOG = tables()


def times(a, b):
    return POW[(LOG[a] + LOG[b]) % 63] if a and b else 0


def power(a, n):
    assert a or n >= 0
    return POW[(LOG[a] * n) % 63] if a else int(n == 0)


def oneplus(v):
    return [v[0] ^ 1] + v[1:]


def add(a, b):
    assert len(a) == len(b)
    return [x ^ y for x, y in zip(a, b)]


def scale(a, v):
    return [times(a, x) for x in v]


def multiply(a, b):
    assert len(a) == len(b)
    out = [0] * len(a)
    for i, x in enumerate(a):
        if x:
            for j, y in enumerate(b[:len(a) - i]):
                out[i + j] ^= times(x, y)
    return out


def series_power(a, n):
    assert a[0]
    # In the truncated unit group this modulus kills both factors.
    n %= 63 * (1 << (len(a) - 1).bit_length())
    out = [1] + [0] * (len(a) - 1)
    while n:
        if n & 1:
            out = multiply(out, a)
        n //= 2
        a = multiply(a, a)
    return out


def evaluate(x, y, a, b):
    return add(multiply(series_power(x, a), series_power(y, b)),
               multiply(series_power(oneplus(x), a), series_power(oneplus(y), b)))


def check_critical():
    # Choose points from the original derivative equations by direct testing.
    count = 0
    for a in range(-15, 16, 2):
        for b in range(-15, 16, 2):
            if a * b >= 0 or min(abs(a), abs(b)) < 3:
                continue
            e = lowbit(a - 1)
            hits = 0
            for z in range(2, 64):
                if power(z, e) == z:
                    continue
                for w in range(2, 64):
                    if w in (z, power(z, e)):
                        continue
                    m = times(power(z, a - 1), power(w, b))
                    if m != times(power(z ^ 1, a - 1), power(w ^ 1, b)):
                        continue
                    c = times(times(m, power(z, e) ^ z), power(times(z, z ^ 1), -e))
                    fw = times(times(m, z ^ w), power(times(w, w ^ 1), -1))
                    assert c and fw
                    x, y = [z, 1] + [0] * (e - 1), [w] + [0] * e
                    assert evaluate(x, y, a, b) == [m] + [0] * (e - 1) + [c]
                    y[e] = times(c, power(fw, -1))
                    assert evaluate(x, y, a, b) == [m] + [0] * e
                    dx = evaluate(x, y, a - 1, b)
                    assert not any(dx[:e]) and dx[e]
                    count += 1
                    hits += 1
                    break
                if hits == 4:
                    break
    print(f"{count:,} critical expansions over GF(64) verified")


def step(x, a, b, edge):
    # At infinity put y = x*r, r(0) = 1. The equation becomes
    # (1+x*r)^b + (1+x)^a + edge*x^(a-b)*r^(-b)*(1+x*r)^b = 0.
    # The only term involving edge through degree a-b has coefficient edge.
    order = a - b
    assert len(x) == order + 1 and x[:2] == [0, 1]
    target = series_power(oneplus(x), a)
    target[order] ^= edge
    r = oneplus(series_power(target, pow(b, -1, 1 << order.bit_length())))
    assert r[:2] == [0, 1]
    assert series_power(oneplus(r), b) == target
    return r


def check_ties():
    count = 0
    for a in range(5, 22, 2):
        for b in range(3, a, 2):
            n = a - b
            x = [0, 1] + [0] * (n - 1)
            for length in (1, 2, 3):
                for positive in (True, False):
                    q = lowbit(a - 1 if positive else b + 1)
                    m = (a - 1) // q if positive else a
                    r = b if positive else (b + 1) // q
                    for partial in (True, False):
                        roots = []
                        for last in (2, 3):
                            z = x
                            for i in range(length):
                                z = step(z, a, b, 5 if i + 1 < length else last)
                            # p for the terminal slot, normalized at a partial
                            # transition by its Bth root of unity.
                            p = series_power(oneplus(z), -1)
                            if partial:
                                p = series_power(p, a * pow(b, -1, 1 << n.bit_length()))
                                assert series_power(p, b) == series_power(oneplus(z), -a)
                            root = oneplus(multiply(series_power(p, m),
                                                    series_power(oneplus(x), r)))
                            roots.append(root)
                        assert add(*roots) == [0] * n + [1]
                        count += 1
    print(f"{count:,} derivative ties with varied coefficients verified")


if __name__ == "__main__":
    check_table()
    check_grid()
    check_critical()
    check_ties()
