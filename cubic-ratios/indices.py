"""Finite verification index for the classification of (2^b+1)/3 in odd degree."""
from math import gcd, isqrt
from collections import Counter

SMALL_PRIMES = (3, 5, 7, 11, 13, 17, 19, 23, 29, 31)


def positive(n, b):
    return b % n in (0, 3 % n, -3 % n) or 3*b % n in (1, n-1)


def classify(n, b):
    if b == 1:
        return 'linear'
    if n > 4*b+3:
        return 'small'
    for length in range(2, n//18 + 1):
        r = b*length % n
        twist = min(r, n-r)
        if twist == 0:
            if n > 24*length*length and gcd(length, b*length//n) == 1:
                return 'cycle'
            continue
        if length == 3 and twist in (1, 3):
            continue
        k = (length*b - (r if r == twist else r-n))//n
        g = gcd(length, twist)
        if gcd(g, k) == 1 and g*(18*length + 6*twist + 6) < n:
            return 'path'
    return 'witness'


def cases():
    for n in range(5, 228, 2):
        if any(n % j == 0 for j in range(3, isqrt(n)+1, 2)):
            continue
        for b in range(1, n//2+1):
            if not positive(n, b):
                yield n, b, classify(n, b)
    for p in SMALL_PRIMES:
        for m in range(p, 60*p+7, 2):
            if any(m % a == 0 for a in range(3, p, 2)):
                continue
            n = p*m
            proper = [j for j in range(3, n, 2) if n % j == 0]
            for a in range(m):
                if not positive(m, a):
                    continue
                for i in range(p):
                    b = a+i*m
                    if 1 <= b <= n//2 and not positive(n, b):
                        if all(positive(j, b) for j in proper):
                            yield n, b, classify(n, b)


if __name__=='__main__':
    records = list(cases())
    print(Counter(kind for n, b, kind in records))
    print(max(n for n,b,kind in records if kind == 'witness'))

