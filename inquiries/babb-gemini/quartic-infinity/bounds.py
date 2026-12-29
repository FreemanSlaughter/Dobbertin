#!/usr/bin/env python3
"""Sufficient tests at infinity for a normalized rational quartic support."""
import argparse
import csv
from functools import cache
from math import gcd


def times_x(row, step):
    """Multiply by X**step in Z[X]/(X**e-2)."""
    k, t = divmod(step, len(row))
    return tuple(x << (k + 1) for x in row[len(row)-t:]) + tuple(
        x << k for x in row[:len(row)-t])


def solve(e, r, s):
    """Return the determinant in absolute value, denominator and primitive inverse."""
    A = [[0]*(e+1) for _ in range(e)]
    for i in range(e):
        A[i][i] = 1
        for j in r, s:
            A[(i+j) % e][i] += 1 << ((i+j)//e)
    A[0][e] = 1
    last = 1
    for i in range(e-1):
        if not A[i][i]:
            j = next(j for j in range(i+1,e) if A[j][i])
            A[i], A[j] = A[j], A[i]
        p = A[i][i]
        for j in range(i+1, e):
            x = A[j][i]
            for k in range(i+1,e+1):
                A[j][k] = (p*A[j][k]-x*A[i][k])//last
        last = p
    N = abs(A[-1][e-1])
    v = [0]*e
    for j in reversed(range(e)):
        v[j] = (N*A[j][e]-sum(A[j][k]*v[k] for k in range(j+1,e)))//A[j][j]
    g = gcd(N, *v)
    w = tuple(x//g for x in v)
    D = N//g
    assert tuple(map(sum, zip(w, times_x(w,r), times_x(w,s)))) == (D,)+(0,)*(e-1)
    return N, D, w


def exposure(e, d, gaps):
    if not d % e or gaps.count(d) != 1:
        return False
    # A cheapest alternative uses strictly smaller gaps only.
    smaller = [j for j in gaps if j < d and j % e]
    if not smaller:
        return True
    if d % e in (j % e for j in smaller):
        return False
    best = [0] + [d+1]*(e-1)
    for _ in range(e-1):
        old = best[:]
        for i, val in enumerate(old):
            for j in smaller:
                if val+j <= d:
                    t = (i+j) % e
                    if t == d % e:
                        return False
                    if best[t] > val+j:
                        best[t] = val+j
        if old == best:
            break
    return True


def additive(e, a, b, c):
    if a == gcd(a, e):
        return False
    r, s = b-a, c-a
    if r % a and r % e:
        return True
    L = r, s, b, c
    return any(u % a and exposure(e, u, L) for u in (s,b,c))


@cache
def inverse(e, r, s):
    N, D, w = solve(e,r,s)
    u = times_x(w,1)
    Q = gcd(D, *(w[i]*u[j]-u[i]*w[j] for i in range(e) for j in range(i)))
    large_prime = N
    while large_prime % 3 == 0:
        large_prime //= 3
    return D, w, Q, large_prime > 1


def info(j, w, D, Q):
    v = tuple(x-y for x, y in zip(times_x(w,j), w))
    g = gcd(D,*v)
    return g % Q != 0, D//g, sum(gcd(D,x) for x in v if x % D)


def test(e, a, b, c):
    if additive(e, a, b, c):
        return 'A'
    D, w, Q, large = inverse(e, b-a, c-a)
    if a == 1 and large:
        return 'C'
    if D == 1:
        return 'X'
    eig, m, t = info(a,w,D,Q)
    if m == 1:
        return 'X'
    for d in a,b,c:
        if not exposure(e,d,(a,b,c)):
            continue
        eig2, m2, u = (eig,m,0) if a == d else info(d,w,D,Q)
        if m2 == 1:
            continue
        if eig and eig2:
            return 'B'
        if 2*(t+u) < D:
            return 'G'
        if (2*e+1)*e*m2 + 4*e*m < m*m2:
            return 'U'
    return 'X'


def limit(e):
    """Floor of the real upper bound, calculated exactly."""
    return 43*e + ((e**(18*e)).bit_length()-1)


def grid(max_e, out):
    counts = csv.writer(out,lineterminator='\n')
    counts.writerow(['e','limit','A','B','C','G','U','X','residual'])
    for e in range(2, max_e+1):
        inverse.cache_clear()
        L = limit(e)
        hist = dict.fromkeys('ABCGUX',0)
        residual = []
        for a in range(1,L-1):
            g = gcd(a,e)
            for b in range(a+1,L):
                g2 = gcd(b,g)
                if g < a and (b-a)%e and b%a and g2 == 1:
                    hist['A'] += L-b
                    continue
                for c in range(b+1,L+1):
                    if g2 > 1 and gcd(c,g2)>1:
                        continue
                    t = test(e,a,b,c)
                    hist[t] += 1
                    if t == 'X':
                        residual.append(f'{a}/{b}/{c}')
        counts.writerow([e,L,*hist.values(),' '.join(residual)])
        out.flush()


if __name__ == '__main__':
    import sys
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('numbers',nargs='+',type=int,
                        help='e a b c for one support, or maximum e for --grid')
    parser.add_argument('--grid',action='store_true')
    args = parser.parse_args()
    if args.grid and len(args.numbers) == 1:
        grid(*args.numbers,sys.stdout)
    elif not args.grid and len(args.numbers) == 4:
        e,a,b,c = args.numbers
        if not (e>=2 and 0<a<b<c and gcd(e,a,b,c)==1):
            parser.error('require e >= 2, 0 < a < b < c and gcd(e,a,b,c) = 1')
        print(test(e,a,b,c), 'c cutoff',limit(e), 'n cutoff',14*e+6*c)
    else:
        parser.error('supply four integers, or --grid and one integer')
