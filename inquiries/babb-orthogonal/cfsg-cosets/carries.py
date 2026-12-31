"""All-length parity certificate for 1 + theta - theta^2, theta^3 = 2.

State transitions act on row vectors. A binary matrix is a list of integer
row masks. The recurrence is checked on the whole matrix in both cases.
"""
from functools import lru_cache
from itertools import product
import csv

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

ZERO = (0, 0, 0)
TERMS = [ZERO, (1, 0, 0), (0, 1, 0), (0, 0, 1)]
WEIGHTS = {(1, 2, 3): {2, 4, 8, 10, 13, 14, 16, 17, 19, 20, 22, 23},
           (1, 3, 6): {1, 4, 5, 7, 11, 13, 14, 16, 17, 22}}
PREFIX = 26
PREPERIOD = 27
PERIOD = 72


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def subtract(a, b):
    return tuple(x-y for x, y in zip(a, b))


def xor(values):
    result = 0
    for v in values:
        result ^= v
    return result


def matrix_check(include_linear):
    """Check one of F_p^M, (F_p F_1)^M and return the two trace sequences."""
    options = TERMS if include_linear else [ZERO]

    @lru_cache(None)
    def choices(u):
        out = []
        for r in TERMS:
            x = add(u, r)
            t = tuple(y % 2 for y in x)
            if t in options:
                out.append((r, tuple(y//2 for y in add(x, t))))
        return out

    @lru_cache(None)
    def successors(state):
        u, v, w = state
        return tuple((add(v, r), subtract(w, r), y) for r, y in choices(u))

    # A box containing every possible terminal carry. Discard states
    # unreachable after 14 ordinary steps. Check forward closure throughout.
    third = [c for c in product(range(4), repeat=3) if sum(c) <= 3]
    second = {subtract(c, r) for c in third for r in TERMS}
    first = {add(c, r) for c in second for r in TERMS}
    box = set(product(first, second, third))
    assert len(box) == 80000
    for step in range(14):
        new = {y for c in box for y in successors(c)}
        assert new <= box
        box = new
    assert len(box) == (2377 if include_linear else 37)
    assert box == {y for c in box for y in successors(c)}
    index = {c: j for j, c in enumerate(sorted(box))}
    size = len(index)

    @lru_cache(None)
    def paths(c, steps):
        if steps == 0:
            return 1 << index[c]
        return xor(paths(y, steps-1) for y in successors(c))

    prefix = {s: [paths((add(u, s), v, w), PREFIX) for u, v, w in index]
              for s in WEIGHTS}
    incoming = [[] for _ in index]
    for c, i in index.items():
        for y in successors(c):
            incoming[index[y]].append(i)

    # W is the transpose of N^j. Dotting row masks gives tr(prefix N^j).
    W = [1 << i for i in range(size)]
    values = {s: [] for s in WEIGHTS}
    for j in range(PREPERIOD+PERIOD):
        if j == PREPERIOD:
            save = W
        for s in WEIGHTS:
            values[s].append(sum((a & b).bit_count()
                                 for a, b in zip(prefix[s], W)) % 2)
        W = [xor(W[x] for x in row) for row in incoming]
    assert W == save
    paths.cache_clear()
    successors.cache_clear()
    return values


def infinite():
    f, g = (matrix_check(t) for t in (False, True))
    for i in range(PREPERIOD+PERIOD):
        n = PREFIX+i
        if n % 3:
            for s, residues in WEIGHTS.items():
                assert f[s][i] == 0
                assert f[s][i] ^ g[s][i] == int(n % 24 in residues)
            assert any(f[s][i] ^ g[s][i] for s in WEIGHTS)
    print('Cubic parity verified with matrices of orders 37 and 2377')


def power(x, k, f):
    """Exponentiate modulo a monic polynomial over F_2."""
    top = 1 << (f.bit_length()-1)

    def mul(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            a *= 2
            if a >= top:
                a ^= f
            b //= 2
        return c

    out = 1
    while k:
        if k & 1:
            out = mul(out, x)
        x = mul(x, x)
        k //= 2
    return out


def primitive(n, f):
    M = (1 << n)-1
    if f.bit_length() != n+1 or power(2, M, f) != 1:
        return False
    h = M
    i = 3
    while i*i <= h:
        if h % i == 0:
            if power(2, M//i, f) == 1:
                return False
            while h % i == 0:
                h //= i
        i += 2
    return h == 1 or power(2, M//h, f) != 1


def degrees():
    return [n for n in range(2, PREFIX) if n % 3]


def exponent(n):
    M = (1 << n)-1
    r = 1 << pow(3, -1, n)
    return (r-r*r) % M+1


def derivative(x, d, f):
    return power(x, d, f) ^ power(x ^ 1, d, f)


HEADER = ['n', 'field_polynomial', 'd', 'apn', 'x', 'y', 'derivative']


def small_rows():
    for n in degrees():
        f = next(u for u in range((1 << n)+1, 2 << n, 2) if primitive(n, u))
        d = exponent(n)
        seen = {}
        for x in range(0, 1 << n, 2):
            value = derivative(x, d, f)
            if value in seen:
                yield [n, f, d, 0, seen[value], x, value]
                break
            seen[value] = x
        else:
            yield [n, f, d, 1, '', '', '']


def small():
    with open('cubic.csv', newline='') as file:
        rows = csv.reader(file)
        assert next(rows) == HEADER
        for n, row in zip(degrees(), rows, strict=True):
            degree, f, d, apn = map(int, row[:4])
            assert len(row) == 7 and degree == n and d == exponent(n)
            assert primitive(n, f) and apn == int(n == 5)
            if apn:
                assert row[4:] == ['', '', '']
                image = {derivative(x, d, f) for x in range(0, 1 << n, 2)}
                assert len(image) == 1 << (n-1)
            else:
                x, y, result = map(int, row[4:])
                assert 0 <= x < y < 1 << n and x % 2 == y % 2 == 0
                assert derivative(x, d, f) == derivative(y, d, f) == result
    print(len(degrees()), 'small cubic specializations checked')


def check():
    small()
    infinite()


if __name__ == '__main__':
    import sys
    if sys.argv[1:] == ['--write']:
        with open('cubic.csv', 'w', newline='') as out:
            writer = csv.writer(out, lineterminator='\n')
            writer.writerow(HEADER)
            writer.writerows(small_rows())
    elif sys.argv[1:]:
        raise SystemExit('Usage: python3 -B carries.py [--write]')
    check()
