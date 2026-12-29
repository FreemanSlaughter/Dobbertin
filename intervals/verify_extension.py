#!/usr/bin/env python3
"""Complete every interval through height 127. Run verify_short.py first."""
from collections import Counter
from csv import reader
from math import gcd
from verify_short import HERE, PRIMES, FIELDS, ratios, intervals, families, check, power


def fraction_theorem(a, b, n):
    """Report III Theorem 3 with positive denominator |b| and numerator ±a."""
    h = abs(b)
    assert 1 < h < a and gcd(a,h)==1 and a%2 and h%2
    k = 1 if b > 0 else 3
    D = k*a*h - 3
    # Write G as Gnum/(k*h) and check Q+1-10D > G sqrt(Q) exactly.
    Gnum = (2 + (h-(4 if b>0 else 2))*D)*k*h + D*D
    Q = 1 << n
    left = Q + 1 - 10*D
    return left > 0 and (left*k*h)**2 > Gnum*Gnum*Q


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    seen = set()
    with (HERE/'short.csv').open() as f:
        for row in reader(f):
            a,b,n,x,y = map(int,row)
            assert (a,b,n) not in seen
            seen.add((a,b,n))
    assert seen == {(a,b,n) for a,b in ratios() for n,_ in intervals(a,b)}
    extra = {}
    with (HERE/'extension.csv').open() as f:
        for row in reader(f):
            a,b,n,x,y = map(int,row)
            assert (a,b,n) not in extra
            extra[a,b,n] = x,y
    std = {}
    for n,tail in FIELDS.items():
        mod = (1 << n) | tail
        assert n in PRIMES and mod & 1 and mod.bit_count()%2 and power(2,1<<n,mod)==2
        std[n] = families(n)
    original, theorem, witness = Counter(), Counter(), Counter()
    for a,b in ratios():
        t = 1+a.bit_length()
        for n in PRIMES:
            if not 4*t < n <= 8*t:
                continue
            mask = (1 << n)-1
            assert gcd(a*b,mask)==1 and a*pow(b,-1,mask)%mask not in std[n]
            if (a,b,n) in seen:
                original[n] += 1
                continue
            assert a>63 and abs(b)>31 and n>37
            if fraction_theorem(a,b,n):
                theorem[n] += 1
                continue
            x,y = extra.pop((a,b,n))
            check(a,b,n,x,y,std)
            witness[n] += 1
    assert not extra
    print("n    first file  theorem  new collision")
    for n in FIELDS:
        print(f"{n:2d} {original[n]:11d} {theorem[n]:8d} {witness[n]:14d}")
    counts = tuple(sum(x.values()) for x in (original,theorem,witness))
    assert counts == (13004,8504,1432)
    print(sum(counts), "interval cases covered.")


if __name__ == "__main__":
    main()
