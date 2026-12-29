#!/usr/bin/env python3
"""Check the exhaustive short-interval scan and the auxiliary stability certificates."""
from collections import Counter
from csv import reader
from math import gcd, isqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PRIMES = tuple(n for n in range(2, 65) if all(n % p for p in range(2, isqrt(n)+1)))
FIELDS = {13:27, 17:9, 19:39, 23:33, 29:5, 31:9, 37:63, 41:9,
          43:89, 47:33, 53:71, 59:123, 61:39}


def families(n):
    """All rotations and inverses of standard powers for primes n>5."""
    mask = (1 << n) - 1
    reps = {-1, (1 << (n//2)) + 3,
            (1 << (n//2)) + (1 << ((-pow(4,-1,n)) % n)) - 1}
    for i in range(1,n):
        reps.update([1+(1<<i), 1-(1<<i)+(1<<(2*i))])
    shifted = {(z << j) % mask for z in reps for j in range(n)}
    return shifted | {pow(z,-1,mask) for z in shifted if gcd(z,mask)==1}


def ratios():
    # Only b=1 can give a Gold or Kasami integer in the chosen orientation.
    standard = {v for j in range(1,8) for v in [1+(1<<j), 1-(1<<j)+(1<<(2*j))]}
    for a in range(3,128,2):
        for h in range(1,a,2):
            if gcd(a,h) != 1:
                continue
            for b in (h,-h):
                if b != 1 or a not in standard:
                    yield a,b


def intervals(a,b):
    t = 1+a.bit_length()
    full = a <= 63 or abs(b) <= 31
    samples = [n for n in PRIMES if 4*t < n <= 8*t and (full or n <= 37)]
    assert samples
    # The old Bézout bound with one variable gives K=a*b for b>0,
    # K=2*a*abs(b) for b<0. Use auxiliary samples to meet 2*product>=K.
    K = a*abs(b)*(2 if b<0 else 1)
    prod = 1
    for n in samples:
        prod *= n
        yield n, 'full' if full else 'first'
    if not full:
        for n in (31,29):
            if 2*prod >= K:
                break
            assert n not in samples
            prod *= n
            yield n, 'auxiliary'
    assert 2*prod >= K


def mul(x,y,mod):
    z=0
    while y:
        z ^= x << ((y & -y).bit_length()-1)
        y &= y-1
    while z.bit_length() >= mod.bit_length():
        z ^= mod << (z.bit_length()-mod.bit_length())
    return z


def power(x,d,mod):
    v=1
    for bit in bin(d)[2:]:
        v=mul(v,v,mod)
        if bit=='1':
            v=mul(v,x,mod)
    return v


def check(a,b,n,x,y,standard,fields=FIELDS):
    mask=(1<<n)-1
    mod=(1<<n)+fields[n]
    assert gcd(a*b,mask)==1
    d = a*pow(b,-1,mask) % mask
    assert d not in standard[n]
    assert 2<=x<=mask and 2<=y<=mask and x^y>=2
    X,U,Y,V=[power(z,d,mod) for z in (x,x^1,y,y^1)]
    assert X^U^Y^V==0
    assert mul(X,x^1,mod)!=mul(U,x,mod) or mul(X,y,mod)!=mul(Y,x,mod)


def main():
    if not __debug__:
        raise SystemExit('Run without -O.')
    standard={}
    for n,tail in FIELDS.items():
        assert n in PRIMES and n>5 and 0<tail<(1<<n)
        # For n prime, all factors of a divisor of T^(2^n)+T have
        # degrees 1 or n. There are no linear factors.
        mod=(1<<n)+tail
        assert mod&1 and bin(mod).count('1')%2
        assert power(2,1<<n,mod)==2
        standard[n]=families(n)
    counts=Counter()
    sizes=Counter()
    fields=Counter()
    with (HERE/'short.csv').open() as f:
        rows=reader(f)
        for a,b in ratios():
            sizes['total']+=1
            if a<=63:
                sizes['small']+=1
            elif abs(b)<=31:
                sizes['narrow']+=1
            else:
                sizes['wide']+=1
            for n,kind in intervals(a,b):
                i,j,p,x,y=map(int,next(rows))
                assert (i,j,p)==(a,b,n)
                check(a,b,n,x,y,standard)
                counts[kind]+=1
                fields[n]+=1
        assert next(rows,None) is None
    print('Representatives',dict(sizes))
    print('Certificates',dict(counts))
    print('By degree',sorted(fields.items()))
    print('All short-interval checks passed.')


if __name__=='__main__':
    main()
