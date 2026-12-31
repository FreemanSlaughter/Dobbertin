"""Check the finite part of eleven.tex. Python 3.10+, no packages needed.

The proof depends on the geometric estimates in the note. This script
verifies the arithmetic in those tests and all individual field witnesses.
No search code is imported. With --jobs, emit optional search inputs.
"""
from collections import Counter
import csv
from functools import cache
from math import gcd, prod
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run without -O to enable verification")

LIMIT = 500
SMALL = {
    2: (0,), 3: (0, 1), 4: (0,), 5: tuple(range(5)), 6: (0,),
    7: (0, 1, 2, 4, 5, 6), 8: (0,), 9: (0, 1, 3, 4), 10: (0,),
    11: (0, 1, 5), 12: (0,), 13: (0, 1), 14: (0,), 15: (0, 1), 16: (0,),
}


def remainder(x, f):
    while x.bit_length() >= f.bit_length():
        x ^= f << (x.bit_length() - f.bit_length())
    return x


def multiply(x, y, f):
    z = 0
    while y:
        low = y & -y
        z ^= x << (low.bit_length() - 1)
        y ^= low
    return remainder(z, f)


def power(x, d, f):
    y = 1
    for i in range(d.bit_length() - 1, -1, -1):
        y = multiply(y, y, f)
        if (d >> i) & 1:
            y = multiply(y, x, f)
    return y


@cache
def irreducible(f):
    n = f.bit_length() - 1
    x = 2
    for _ in range(n // 2):
        x = multiply(x, x, f)
        a, b = f, x ^ 2
        while b:
            a, b = b, remainder(a, b)
        if a != 1:
            return False  # a factor of degree at most n/2
    return True


@cache
def tail(n):
    return next(t for t in range(1, 1 << n, 2) if irreducible((1 << n) | t))


def small_test(n):
    """Use log tables built from a verified full cycle of nonzero elements."""
    order = (1 << n) - 1
    f = (1 << n) | tail(n)
    for g in range(2, order + 1):
        log = [-1] * (order + 1)
        exp = []
        x = 1
        while log[x] < 0:
            log[x] = len(exp)
            exp.append(x)
            x = multiply(x, g, f)
        if len(exp) == order:
            break
    assert len(exp) == order and x == 1
    good = []
    for t in range(n):
        d = 11 + (1 << t)
        values = {1}  # the pair 0,1
        for x in range(2, order, 2):
            values.add(exp[d * log[x] % order] ^ exp[d * log[x + 1] % order])
        if len(values) == (1 << (n - 1)):
            good.append(t)
    return tuple(good)


def short(n, d):
    """Positive integers, Report III, Theorem 3. Test both exceptions."""
    assert d > 1 and d % 2
    q = (d - 1) & (1 - d)
    if d in (q + 1, q*q - q + 1):
        return False
    D = d - 3
    G = D*D - 3*D + 2
    N = (1 << n) + 1 - 10*D
    return N > 0 and N*N > (1 << n) * G*G


def betti(dim, degrees):
    # Update the generating series by one factor 1/(1-(d-1)X) at a time.
    h = [1] + [0]*dim
    for d in degrees:
        for a in range(1, dim + 1):
            h[a] += (d-1)*h[a-1]
    return dim + 1 + prod(degrees)*sum(h)


@cache
def bound(ell, r):
    u = abs(r)
    options = []
    for k in range(u + 1):
        q = [1 << ((i+k)//ell) for i in range(ell)]
        rows = [10 + a if r > 0 else 11*a for a in q]
        options.append(betti(ell, rows + [2]*(2*(u-k))))
    return min(options)


def reason(n, t, previous):
    if t == 0 or (t == 1 and n % 2):
        return 'positive'
    if any(t % h not in previous[h] for h in divisors(n)):
        return 'subfield'
    d = 11 + (1 << t)
    if gcd(d, (1 << n) - 1) != (1 if n % 2 else 3):
        return 'gcd'
    assert t >= 2
    if short(n, d) or short(n, 1 + (11 << (n-t))):
        return 'integer'
    for ell in range(2, 9):
        if gcd(ell, n) != 1:
            continue
        a = ell*t % n
        for r in (a, a-n):
            if abs(r) < n//3 and gcd(ell, r) == 1 and bound(ell, r)**2 < 1 << n:
                return 'shift'
    for p in (2, 3):
        h, rem = divmod(n, p)
        if rem == 0 and h > 50 and t >= h and t % h in (0, 1):
            return 'conjugate'
    return 'witness'


@cache
def divisors(n):
    return tuple(h for h in range(2, n) if n % h == 0)


def classify():
    assert (64**20 < 2**21 * 31**20 and 74*25 < 4*(LIMIT+1))
    for p in (2, 3):
        assert betti(p, [12]*p)**2 < 2**50
    previous = {}
    counts = Counter()
    needed = []
    for n in range(2, LIMIT + 1):
        if n <= 16:
            previous[n] = small_test(n)
            assert previous[n] == SMALL[n], (n, previous[n])
            counts['small'] += n
            continue
        good = []
        for t in range(n):
            step = reason(n, t, previous)
            counts[step] += 1
            if step == 'positive':
                good.append(t)
            if step == 'witness':
                needed.append((n,t))
        previous[n] = tuple(good)
    assert counts.total() == LIMIT*(LIMIT+1)//2 - 1
    return counts, needed


def verify_witnesses(needed, path):
    with path.open() as stream:
        reader = csv.reader(stream)
        assert next(reader) == ['m', 'n', 't', 'tail', 'x', 'y']
        seen = []
        for m, n, t, b, x, y in reader:
            n, t, b = int(n), int(t), int(b)
            assert m == '11' and 17 <= n <= LIMIT and 0 <= t < n
            seen.append((n, t))
            assert 0 < b < 1 << n
            f = (1 << n) | b
            assert irreducible(f), (n, b)
            x, y = int(x, 16), int(y, 16)
            assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
            d = 11 + (1 << t)
            assert not (power(x, d, f) ^ power(x ^ 1, d, f) ^
                        power(y, d, f) ^ power(y ^ 1, d, f)), (n, t)
        assert seen == needed, (set(needed)-set(seen), set(seen)-set(needed))


def jobs(needed):
    for n, t in needed:
        def cost(ell, r):
            return 11**ell + (1 << r) - 1 if r >= 0 else 11**ell << -r
        _, ell, s = min((cost(e,r), e, r) for e in range(1,6)
                        for r in (e*t % n, e*t % n - n))
        assert abs(s) < 25 and n < 192
        print(11, n, t, tail(n), ell, s)


if __name__ == '__main__':
    counts, needed = classify()
    if sys.argv[1:] == ['--jobs']:
        jobs(needed)
    else:
        assert not sys.argv[1:], 'only option is --jobs'
        verify_witnesses(needed, Path(__file__).with_name('witnesses.csv'))
        print(f'All {counts.total():,} positions for 2 <= n <= {LIMIT}', dict(counts))
        print(f'All {len(needed)} direct collisions verified through n={max(needed)[0]}')
