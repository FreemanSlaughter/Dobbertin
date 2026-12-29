#!/usr/bin/env python3
"""Recompute induction, numerical bounds and all finite certificates directly."""
from collections import Counter
from fractions import Fraction
from functools import cache
from math import comb, gcd, isqrt, prod
from pathlib import Path
import csv
import sys

if not __debug__:
    raise RuntimeError("Run without -O")
HERE = Path(__file__).resolve().parent
M_VALUES = (7, 13)
EXCLUDED = {7: (0, 1, 2), 13: (0, 2, 3)}
LIMIT = 17
# The small dimensions include reductions with collisions of binary positions.
SMALL = {
    7: {
        2: (1,),
        3: (),
        4: (1,),
        5: (1, 2, 3, 4),
        6: (),
        7: (1, 2, 3, 4, 5, 6),
        8: (1, 5),
        9: (),
        10: (1, 7),
        11: (1, 8),
        12: (),
        13: (1, 6, 10),
        14: (1, 11),
        15: (),
        16: (1, 13),
    },
    13: {
        2: (1,),
        3: (2,),
        4: (3,),
        5: (0, 1, 2, 3, 4),
        6: (),
        7: (1, 2, 4, 5, 6),
        8: (),
        9: (2, 8),
        10: (),
        11: (2,),
        12: (),
        13: (2,),
        14: (),
        15: (2,),
        16: (),
    },
}
WEIGHT_FOUR = {
    7: {5: (3, 4), 7: (3, 4, 5, 6), 8: (5,), 10: (7,), 11: (8,), 13: (6, 10)},
    13: {5: (1, 4), 7: (1, 4, 5, 6), 9: (8,)},
}
COUNTS = {
    7: dict(integer=2282, twist=2610, witness=291),
    13: dict(integer=1690, twist=1733, witness=446),
}


def divisor_list(n):
    return [i for i in range(2, n // 2 + 1) if n % i == 0]


def least_factor(n):
    for p in range(2, isqrt(n) + 1):
        if n % p == 0:
            return p
    return n


def rem(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def poly_gcd(x, y):
    while y:
        x, y = y, rem(x, y)
    return x


SQUARE = [sum(((a >> j) & 1) << (2 * j) for j in range(8)).to_bytes(2, 'little')
          for a in range(256)]


def square(x, f):
    raw = b''.join(SQUARE[b] for b in x.to_bytes((x.bit_length() + 7) // 8, 'little'))
    return rem(int.from_bytes(raw, 'little'), f)


def multiply(x, y, f):
    z = 0
    while x:
        low = x & -x
        z ^= y << (low.bit_length() - 1)
        x ^= low
    return rem(z, f)


def power(x, e, f):
    y = 1
    for bit in bin(e)[2:]:
        y = square(y, f)
        if bit == '1':
            y = multiply(y, x, f)
    return y


def irreducible(n, tail):
    assert 0 < tail < 1 << n
    f = (1 << n) | tail
    x = 2
    for i in range(1, n + 1):
        x = square(x, f)
        if i < n and (i < 8 or n % i == 0) and poly_gcd(f, x ^ 2) != 1:
            return False
    return x == 2


@cache
def field_tail(n):
    for t in range(3, 1 << n, 2):
        if t.bit_count() % 2 == 0 and irreducible(n, t):
            return t
    raise AssertionError(n)


def small_test():
    # All t, including the tied positions, for the proper-divisor tests.
    tables = {m: {} for m in M_VALUES}
    for n in range(2, LIMIT):
        q = 1 << n
        f = q | field_tail(n)
        logs = [0] * q
        for g in range(2, q):
            exps = [1]
            while True:
                x = multiply(g, exps[-1], f)
                if x == 1:
                    break
                logs[x] = len(exps)
                exps.append(x)
            if len(exps) == q-1:
                break
        assert len(exps) == q-1
        for m in M_VALUES:
            positive = []
            for t in range(n):
                e = m + (1 << t)
                seen = set()
                for x in range(0, q, 2):
                    a = exps[e * logs[x] % (q-1)] if x else 0
                    v = a ^ exps[e * logs[x ^ 1] % (q-1)]
                    if v in seen:
                        break
                    seen.add(v)
                else:
                    positive.append(t)
            tables[m][n] = tuple(positive)
    return tables


def allowed(m, t, n):
    if n < LIMIT:
        return t in SMALL[m][n]
    if m == 7:
        return t in (1, n - 3) and n % 3 != 0
    return t == 2 and n % 2 != 0


@cache
def betti(m, ell, s, k):
    assert 0 <= k <= min(8, abs(s))
    last = m - 1 + (1 << k) if s > 0 else m << k
    degrees = [m] * (ell - 1) + [2] * (2 * (abs(s) - k)) + [last]

    def series(values):
        a = [1] + [0] * ell
        for v in values:
            for i in range(1, ell + 1):
                a[i] += v * a[i-1]
        return a

    r = len(degrees)
    P = prod(degrees)
    H = series(degrees)
    total = 0
    for j in range(ell + 1):
        N = P * sum((-1)**i * comb(j+r, i) * H[j-i] for i in range(j+1))
        total += N - ((-1)**j if j else 0)
    shifted = series([b - 1 for b in degrees])
    assert total == ell % 2 + P * sum(shifted[ell::-2])
    return total


def short(m, t, n):
    # The two rotations that put the moving bit at one end.
    q = 1 << n
    for a in (m + (1 << t), (m << (n-t)) + 1):
        assert a & 1 and a.bit_count() == 4 and a != 57
        D = a - 3
        G = (D-1) * (D-2)
        if q + 1 > 10*D and (q + 1 - 10*D)**2 > G*G*q:
            return True
    return False


def twist(m, t, n):
    # Search only for a sufficient test. Negative residues reverse the shift.
    for ell in range(2, min(64, n//5) + 1):
        s = ell * t % n
        if 2 * s > n:
            s -= n
        g = gcd(ell, s)
        if not s or g * (5 * ell + 2 * abs(s)) >= n:
            continue
        if gcd(g, (ell * t - s) // n) != 1:
            continue
        assert n % g == 0 and gcd(n, ell) == g
        if n > g * (19 * ell + 5 * abs(s)):
            return True
        for k in range(min(8, abs(s)) + 1):
            if (betti(m, ell, s, k) - 3)**2 < 1 << (n // g):
                return True
    return False


def candidates(m):
    # Prime n>190 and composite n with p>19 or n>34p^2 have analytic proofs.
    for n in range(LIMIT, 34 * 19**2 + 1):
        p = least_factor(n)
        if p == n:
            if n > 190:
                continue
        elif p > 19 or n > 34 * p**2:
            continue
        divs = divisor_list(n)
        h = n // p
        if h < LIMIT:
            offsets = range(1, n)
        else:
            residues = (1, h-3) if m == 7 else (2,)
            offsets = (u + b*h for b in range(p) for u in residues)
        for t in offsets:
            if t in EXCLUDED[m] or (m == 7 and t == n - 3):
                continue
            if any(not allowed(m, t % d, d) for d in divs):
                continue
            yield n, t


def tasks():
    for m in M_VALUES:
        tally = Counter()
        for n, t in candidates(m):
            if short(m, t, n):
                tally['integer'] += 1
            elif twist(m, t, n):
                tally['twist'] += 1
            else:
                tally['witness'] += 1
                yield m, n, t
        assert tally == COUNTS[m]
        print(f'{m}: {dict(tally)}', file=sys.stderr)


def search_parameters(m, n, t):
    D, ell, s = min((m**ell + (1 << s) - 1 if s > 0 else m**ell << -s, ell, s)
                    for ell in range(1, 16)
                    for s in (ell*t % n, ell*t % n - n) if s)
    assert D % 2 == 0
    return m, n, t, field_tail(n), ell, s


def constants():
    # The two exact degree sums are compared in betti() for every trial.
    ratios = [Fraction(4 * (m - 1), 2 * m - 3) for m in M_VALUES]
    assert max(ratios) == Fraction(24, 11) and max(ratios)**4 < 2**5
    assert max(4 * m * (m - 1) for m in M_VALUES) == 624
    assert 624**2 < 2**19
    assert 2 * 19 * 5 == 190  # area of the open diamond exceeds 4n above 190
    assert 19 + 5 * 3 == 34
    assert 34 // 2 + 5 == 22 < 23
    assert [p for p in range(2, 23) if least_factor(p) == p][-1] == 19
    assert all(p * h <= 34 * p**2 for h in range(2, LIMIT) for p in range(2, h+1))
    for m in M_VALUES:
        e = (m - 1) & -(m - 1)
        assert m - 1 == 3 * e
        assert m * (m - 1) + e == {7: 44, 13: 160}[m]
        assert gcd(3, 3 * m + 1) == 1
    q = 1 << LIMIT
    for a in (7, 11, 21):
        d = a - 3
        g = (d - 1) * (d - 2)
        assert q + 1 > 10 * d and (q + 1 - 10 * d)**2 > g*g*q

    # Appendix constants. The bounds with a free parameter are linear
    # after cancellation. Check the initial value and the slope.
    # 24(2m-3) - 44(m-1) = 4m-28 for m >= 7.
    assert 24 * 2 - 44 == 4 and 24 * 3 - 44 == 28 == 4 * 7
    # Test the least possible inputs and the next dyadic boundaries too.
    for w in range(3, 257):
        m_max = (1 << w) - 1
        alpha = 4 * w + 4
        B = alpha + 10 * w
        C = max(16 * w**2, 7 * B)
        assert (4 * m_max * (m_max - 1))**2 < 1 << alpha
        assert B == 14 * w + 4 and C >= (4 * w)**2 and C >= 7 * B
        for cost in (C, alpha):
            for delta in (0, 1):
                n = 10 * cost + delta
                area = Fraction(2 * n**2, 5 * cost)
                assert (area > 4 * n) == (delta == 1)
    assert [p for p in range(2, 11) if least_factor(p) == p][-1] == 7
    assert 1 - Fraction(1, 7) > 0 and 11 * (1 - Fraction(1, 7)) > 5


def main():
    constants()
    assert small_test() == SMALL
    for m in M_VALUES:
        for n in range(4, LIMIT):
            answers = tuple(t for t in SMALL[m][n] if t not in EXCLUDED[m])
            if n < 14:
                assert answers == WEIGHT_FOUR[m].get(n, ())
            else:
                assert answers == ((n - 3,) if m == 7 and n % 3 else ())
    required = list(tasks())
    assert len(required) == 737 and max(n for m, n, t in required) == 171
    assert betti.cache_info().misses == 9946
    if sys.argv[1:] == ['--tasks']:
        for row in required:
            print(*search_parameters(*row))
        return
    assert not sys.argv[1:]
    with (HERE / 'witnesses.csv').open(newline='') as stream:
        rows = csv.reader(stream)
        assert next(rows) == ['m', 'n', 't', 'tail', 'x', 'y']
        rows = list(rows)
    assert [tuple(map(int, row[:3])) for row in rows] == required
    for m, n, t, tail, x, y in rows:
        m, n, t, tail = map(int, (m, n, t, tail))
        assert field_tail(n) == tail
        x, y = int(x, 16), int(y, 16)
        assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
        f = (1 << n) | tail
        d = m + (1 << t)
        assert power(x, d, f) ^ power(x ^ 1, d, f) == power(y, d, f) ^ power(y ^ 1, d, f)
    print(f'Checked all small tables, 9946 degree lists and {len(rows)} witnesses.')


if __name__ == '__main__':
    main()
