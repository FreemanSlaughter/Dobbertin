#!/usr/bin/env python3
"""All odd primes below the short interval, sorted by rotation and inversion."""
from csv import reader
from collections import Counter
from math import gcd
from verify_short import HERE, PRIMES, FIELDS, ratios, families, check, power

LOW = {3:3, 5:5, 7:3, 11:5, **{n:f for n,f in FIELDS.items() if n <= 31}}


def canonical(d,n):
    mask=(1<<n)-1
    return min((x<<i)%mask for x in (d,pow(d,-1,mask)) for i in range(n))


def cases():
    stats=Counter()
    target=set()
    std={n:families(n) for n in LOW}
    # The dimension-five Dobbertin example is a rotation of the inverse.
    assert 29 in std[5]
    for a,b in ratios():
        t = 1 + a.bit_length()
        for n in PRIMES:
            if n==2 or n>4*t:
                continue
            assert n in LOW
            mask=(1<<n)-1
            if gcd(a*b,mask)>1:
                stats["nonunit"]+=1
                continue
            d=a*pow(b,-1,mask)%mask
            if d in std[n]:
                stats["standard"]+=1
                continue
            c=canonical(d,n)
            if c==1:
                stats["linear"]+=1
                continue
            stats["collisions"]+=1
            target.add((n,c))
    return stats, sorted(target), std


def main():
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for n,f in LOW.items():
        mod=(1<<n)|f
        assert n in PRIMES and mod&1 and mod.bit_count()%2 and power(2,1<<n,mod)==2
    stats,target,std=cases()
    with (HERE/'lower.csv').open() as h:
        rows=reader(h)
        for n,d in target:
            p,c,x,y=map(int,next(rows))
            assert (n,d)==(p,c)
            check(d,1,n,x,y,std,LOW)
        assert next(rows,None) is None
    print(dict(stats),len(target),"orbit representatives")


if __name__=="__main__":
    main()
