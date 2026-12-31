#!/usr/bin/env python3
"""Check the complete forward certificate using independent local recurrences."""

from bisect import bisect_left
from collections import Counter
from csv import reader
from fractions import Fraction as R
from functools import lru_cache
from gzip import open as gzip_open
from math import comb, factorial, gcd
from pathlib import Path


if not __debug__:
    raise SystemExit("Use ordinary Python without -O. Assertions are required.")

HERE = Path(__file__).resolve().parent


def two_part(x):
    assert x > 0
    r = 1
    while x % 2 == 0:
        x //= 2
        r *= 2
    return r


def coverage():
    box = {(a, b, length, u) for a in range(3, 26, 2)
           for b in range(3, 10, 2) for length in range(2, 8)
           for u in range(1, 30) if gcd(length + 1, u) == 1}
    border = set()
    longest = 0
    for b in range(3, 256, 2):
        U = 2 * b
        beta = R(b, U - 1)
        for u in range(1, 20):
            q = 2 ** u
            j = 0
            x = R(12 * q * b * b)
            while x >= 1:
                x *= beta
                j += 1
            rhs = 4 * (j + 2) * (2 * beta) ** j
            for length in range(2, 56):
                if length >= 7:
                    P = U ** length
                    term = (b - 2) * P - (U + 4) * b ** length
                    term -= 3 * U * (b + 1) ** (length - 1)
                    flag = int(b == 3 and 2 ** length > 24 * q * U)
                    test = (U - 6 + 2 * flag) * (U + 1) ** length + q * term
                    if test > P * rhs:
                        longest = max(longest, length)
                        break
                if gcd(length + 1, u) == 1:
                    border.add((U + 1, b, length, u))
            else:
                raise AssertionError((b, u, "no bound through 55"))
    assert (len(box), len(border), len(box & border), longest) == (5232, 8920, 269, 55)
    return box | border


@lru_cache(maxsize=512)
def strata(a, b, length):
    """Return per-place (first order, last order, last differential order + 1).

    Count branches by one-step extension from the tame end. Increasing steps
    push forward the derivative via the two reciprocal partial valuations.
    """
    if length == 0:
        return Counter({(1, 1, 1): 1})
    old = strata(a, b, length - 1)
    out = Counter()
    if a <= b:
        d = gcd(a, b + 1)
        for (x, y, _), n in old.items():
            last = a * y // d
            out[(x * (b + 1) // d, last, last)] += n * d
    else:
        c = two_part(a - 1)
        d = gcd(a - 1, b)
        step = b // d
        for point, n in old.items():
            out[point] += n
            x, y, eta = point
            s, t = step * y, (a - 1) * y // d
            dz = -(a - 1) * s + b * t + min(c * s, t)
            dw = -a * s + (b + 1) * t + s
            updated = step * eta + dz - dw + 2 * (t - s)
            assert t <= updated <= 2 * t - step * x
            out[(step * x, t, updated)] += n * d
    assert sum(n * x for (x, _, _), n in out.items()) == (b + 1) ** length
    assert sum(n * y for (_, y, _), n in out.items()) == a ** length
    return out


def ramification(a, b, length, u):
    """Reconstruct boundary indices and excesses for each target value."""
    q = 2 ** u
    U, V = 2 * b, b + 1
    P, D, G = U ** length, a ** length, b ** length
    c, g, r = two_part(a - 1), gcd(a, b), gcd(a - 1, b)
    zero, pole, one = Counter(), Counter(), Counter()
    extra = 0
    open_bound = q * P + c * D - 2 * min(c * D, q * G)
    x, y = 1, 1

    for i in range(length + 1):
        if i < length:
            odd = b * x if a == U + 1 else 0
            pole[(q * b * x, y, odd)] += g ** i * U ** (length - i)
        else:
            z = a * y - q * b * x
            assert z
            if z < 0:
                pole[(-z, 0, 0)] += 2 * g ** i
            else:
                s = min(z, y, q * x)
                one[(s, min(z, y) - s, 0)] += 2 * g ** i
        x *= b // g
        y *= a // g
        for (first, last, eta), count in strata(a, b, i).items():
            start = q * first
            degree = b * start
            change = min(last, start)
            bracket = min(c * last, start)
            if a > b and first == last and q == c:
                bracket = q * (a - b)
            if i < length:
                # Insert all continuations as ordinary, then replace the
                # two disjoint collections with the special local orders.
                basic = (degree, eta, 0)
                zero[basic] += count * (b - 1) * U ** (length - 1 - i)
                if i + 1 == length:
                    zero[basic] -= count * (r + g - 2)
                    zero[(degree + change, eta - change, 0)] += count * (g - 1)
                    zero[(degree, eta + bracket, 0)] += count * (r - 1)
                continue
            open_bound -= count * min(c * last, start)
            signed = degree - a * last + change
            diff = degree - a * last + eta - last + bracket
            if signed:
                record = (abs(signed), diff - signed, 0)
                if signed > 0:
                    zero[record] += count
                else:
                    pole[record] += count
            elif first != last:
                assert a == c * b + 1 and q > c and diff >= 1
                extra += count * (eta - last + bracket - 1)
            else:
                assert a == c * b + 1 and q == c and count == first == 1
                upper = q * (a - b)
                one[(upper, upper, 0)] += 1

    if c * b + 1 == a:
        J = min(q, c)
        assert open_bound >= 0 and open_bound % J == 0
        one[(J, 1, 0)] += open_bound // J

    M = q * U * (P - G) + 2 * max(0, q * b * G - a * D)
    if a > b:
        for j in range(length + 1):
            y, x = (a - 1) ** j, q * b ** j
            M += comb(length, j) * max(0, a * y - b * x - min(x, y))
    assert M == sum(e * n for (e, _, _), n in pole.items())
    assert M % 2 == 0 and M // 2 >= 81 * q > 4 * min(q, c) + 15
    return M, [Mass(zero), Mass(pole), Mass(one)], extra


class Mass:
    """Calculate F at rational thresholds by cumulative index counts."""

    def __init__(self, places):
        self.entries = []
        totals = Counter()
        for (e, excess, k), count in places.items():
            assert e >= 1 and count >= 0 and excess >= 0
            if count == 0 or e == 1:
                continue
            ratio = R(excess, e)
            self.entries.append((e, excess, count, k, ratio))
            totals[ratio] += e * count
        self.ratios = sorted(totals)
        self.suffix = [0] * (len(totals) + 1)
        for i in reversed(range(len(totals))):
            self.suffix[i] = self.suffix[i + 1] + totals[self.ratios[i]]

    def cost(self, m, finite_one):
        if self.suffix[0] < 2 * m:
            return 0, True
        cap = max((s for s, mass in zip(self.ratios, self.suffix)
                   if mass >= 2 * m and s.numerator * mass >= s.denominator * m),
                  default=R(0))
        total = 0
        for e, excess, count, k, ratio in self.entries:
            fee = min(excess, e * cap.numerator // cap.denominator)
            if k:
                index = bisect_left(self.ratios, ratio / 2)
                if self.suffix[index] < (k + 1) * m:
                    fee = 0
            total += count * (e - 1 + fee)
        return total, not finite_one and not cap


def check_record(columns, todo):
    a, b, length, u, N = map(int, columns[:5])
    todo.remove((a, b, length, u))
    assert columns[5] == "T" and len(columns) == 14
    M, groups, extra = ramification(a, b, length, u)
    assert M == 2 * N
    m = max(5, min(2 ** u, two_part(a - 1)) + 2)
    if a > 2 * b:
        m = max(m, -((-(2 * b) ** (length - 1)) // 12))
    for i in range(1, 5):
        value, clear = (0, True) if extra < 2 * m else (extra, False)
        for j, group in enumerate(groups):
            fee, tame = group.cost(m, j == 2)
            value += fee
            clear = clear and tame
        assert columns[4 + 2 * i:6 + 2 * i] == [str(m), str(value)]
        if clear:
            assert not any(columns[6 + 2 * i:])
            if i == 4:
                assert (a, b, length, u, N) == (7, 3, 7, 1, 4483359)
            return i
        assert value < 2 * M
        possible = (2 * M) // (2 * M - value)
        assert possible >= 2
        lower = -((-M) // possible)
        assert m < lower <= M
        m = lower
    raise AssertionError((a, b, length, u, "incomplete certificate"))


def constants():
    # Exact arithmetic at the endpoints of the wide and adjacent ranges.
    for length in (2, 3):
        coeffs = ((546, 611, 196, 24) if length == 2
                  else (68330, 38595, 14028, 3000, 288))
        for b in range(11, 11 + length + 2):
            U, V = 2 * b, b + 1
            P = U ** length
            symmetric = sum((U - 5) ** i * U ** (length - 1 - i)
                            for i in range(length))
            lower = (2 * (b * (P - 2 * b ** length) - 3 * U * V ** (length - 1))
                     + P - 2 * 3 ** length - (8 * b - 2) * symmetric
                     - 3 * (U - 5) * (b - 5))
            assert lower == sum(v * comb(b - 11, i) for i, v in enumerate(coeffs))
    assert 2 * 5 * R(7, 8) - 6 * R(3, 5) ** 3 + 1 - R(38, 5) > 2 * R(3, 10) ** 4 + R(3, 100)
    assert 2 ** 30 > 300 * 5 ** 7 and 2 ** 23 > 25 * 5 ** 7
    assert 3 * (6 ** 3 - 2 * 3 ** 3) > 3 * 6 * 4 ** 2
    assert 2 * (6 ** 3 - 2 * 3 ** 3) > 3 * 6 * 4 ** 2
    assert 6 ** 3 - 4 * 3 ** 3 > 6 * 4 ** 2
    assert R(36, 16) - 3 == -R(3, 4)
    assert 5 * 16 // 4 - 4 - R(22, 43) > 6
    assert R(2, 3) * 6 ** 8 > R(25, 3) * 3 ** 8 + 6 * 4 ** 8
    assert R(11, 30) * 6 ** 8 > 12 * 3 ** 8 + 6 * 4 ** 8
    assert (2 - R(10, 3) * R(5, 6) ** 8) / 30 > R(1, 36)
    for b in (3, 5, 7):
        t = R(2 * b + 3, 2 * b)
        want = R(2 * b + 8, 3) - R(8, 9)
        assert max(4 * (1 + R(1, b)) / t, 2 + 4 * max(1 / (2 * t), t ** -2)) <= want
    for b in (3, 5, 9, 11, 257):
        assert b - 2 - R(2 * b + 4, 128) - 3 * R(b + 1, 2 * b) ** 6 > R(b, 5)
    assert R(3, 4) * 2 ** 9 > 4 * 48 * R(514, 513) ** 46
    assert R(52, 48) * R(514, 513) ** 4 < 2
    assert R(3, 5) * 2 ** 20 > 4 * 44 * R(6, 5) ** 42
    assert 2 ** 20 > 4 * 62 * R(10, 9) ** 60
    assert R(46, 44) * R(6, 5) ** 2 < 2
    for j, frac, bound, denominator in (
            (3, R(1, 3), R(39, 100), 18), (5, R(19, 60), R(317, 1000), 3000),
            (9, R(28673, 90720), R(316061, 10 ** 6), 2 * 10 ** 6)):
        assert sum(R((-1) ** (i + 1), 2 * factorial(i)) for i in range(1, j + 1)) == frac
        assert frac + R(1, denominator) <= bound


def main():
    constants()
    todo = coverage()
    passes = Counter()
    assert len(todo) == 13883
    with gzip_open(HERE / "bounds.csv.gz", "rt", encoding="ascii", newline="") as source:
        rows = reader(source)
        assert next(rows) == "A,B,L,u,letters,end,m1,D1,m2,D2,m3,D3,m4,D4".split(",")
        for columns in rows:
            passes[check_record(columns, todo)] += 1
    assert not todo
    assert passes == {2: 13844, 3: 38, 4: 1}
    print("13,883 forward settings verified over both required ranges")
    print("Tame conclusion in two, three and four passes: 13,844, 38 and 1")


if __name__ == "__main__":
    main()
