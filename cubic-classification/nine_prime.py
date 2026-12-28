"""Finite reduction for n = 9p. Run with an optional output CSV filename."""
import csv
from itertools import permutations
from math import gcd, isqrt
from sys import argv


def standard(m):
    return {((b-a) % m, (c-a) % m)
            for support in ((0, 2, 3), (0, 1, (m-1)//2))
            for a, b, c in permutations(support)}


def restriction(m, b, c, allowed):
    """0 for excluded, 1 for distinct and 2 for a repeated position."""
    b %= m
    c %= m
    if b == c == 0:
        return 0
    if b == 0 or c == 0:
        return 2 if gcd(b+c-1, m) == 1 else 0
    if b == c:
        return 2 if gcd(b+1, m) == 1 else 0
    return int((b, c) in allowed)


def certifies_tail(P=1427):
    """Exact open-interval covering for b = 3p, p >= P."""
    intervals = []
    for ell in range(3, P, 3):
        t = gcd(ell, 9)
        for A, C in ((18, 26), (19, 22)):
            s = 5*(9*P - t*A*ell)
            if s > 0:
                step = 9*P*t*C
                intervals.append((s, step, ell*step))
    a, b = 0, 1
    while a <= b:
        c, d = a, b
        for s, step, den in intervals:
            # Largest j with (j*step-s)/den strictly below a/b.
            j = (a*den + b*s - 1)//(b*step)
            end = j*step+s
            if end*d > c*den:
                c, d = end, den
        if a*d == b*c:
            return False
        a, b = c, d
    return True


def test(n, b, c):
    # Enumerate exactly the potentially useful multipliers.
    if b == n//3:
        # Nonmultiples of 3 leave the two positions at distance n/3.
        candidates = range(3, n//54+1, 3)
    else:
        candidates = range(1, n//13+1)
    for ell in candidates:
        t = gcd(ell, n)
        A = 13 if t == 1 else 18
        if t*A*ell >= n:
            continue
        x, y = sorted((ell*b % n, ell*c % n))
        s = n-max(x, y-x, n-y)
        if t*(5*A*ell+26*s) < 5*n or t*(5*(A+1)*ell+22*s) < 5*n:
            return True
    return False


def lifts(p):
    m = 3*p
    # Unique normalization of a repeated position modulo 3p.
    for c in range(9*p):
        if c % m and c % 3 and gcd(c-1, m) == 1 and c % p:
            yield m, c
    # Unique normalization for each of the distinct patterns modulo 3p.
    if 5*p <= 258:
        for u, v in ((2, 3), (1, (m-1)//2)):
            for b in range(u, 9*p, m):
                for c in range(v, 9*p, m):
                    yield b, c


def residual():
    if not certifies_tail():
        raise ValueError('incomplete tail cover')
    nine = standard(9)
    for p in range(5, 1427, 2):
        if any(p % d == 0 for d in range(3, isqrt(p)+1, 2)):
            continue
        n = 9*p
        subfield = standard(3*p)
        positive = standard(n)
        for b, c in lifts(p):
            if (b, c) in positive or gcd(n, b, c) != 1:
                continue
            if (b+c) % n == 0 or (2*b-c) % n == 0 or (2*c-b) % n == 0:
                continue
            i = restriction(9, b, c, nine)
            j = restriction(3*p, b, c, subfield)
            if i and j and not test(n,b,c):
                yield p, n, b, c, i-1, j-1


def main():
    rows = list(residual())
    print('Total residual orbits', len(rows))
    for i, j in ((0,0), (0,1), (1,0), (1,1)):
        selected = [r for r in rows if r[-2:] == (i,j)]
        print('Repeated modulo 9,3p', i, j, 'count', len(selected),
              'largest (p,n,b,c)', max((r[:4] for r in selected), default=None))
    if len(argv) > 1:
        with open(argv[1], 'w', newline='') as stream:
            out = csv.writer(stream, lineterminator='\n')
            out.writerow(['p', 'n', 'b', 'c', 'repeated_9', 'repeated_3p'])
            out.writerows(rows)


if __name__ == '__main__':
    main()
