"""Verify the complete d <= 2047 witness list at primes 29 through 67."""
from csv import DictReader
from math import isqrt
from functools import lru_cache

def mul(a,b,n,p):
    z=0
    while b:
        z ^= a << ((b & -b).bit_length()-1)
        b &= b-1
    while z>>n:
        z ^= ((1<<n)|p) << (z.bit_length()-n-1)
    return z

def power(a,d,n,p):
    z=1
    for bit in bin(d)[2:]:
        z=mul(z,z,n,p)
        if bit=='1':z=mul(z,a,n,p)
    return z

def derivative(x,d,n,p):
    return power(x,d,n,p)^power(x^1,d,n,p)

@lru_cache(None)
def field(n,p):
    assert n>=3 and all(n%i for i in range(2,isqrt(n)+1))
    assert 0<p<2**n and (p&1) and not (p.bit_count()&1)
    assert power(2,2**n,n,p)==2
    return True

def small():
    for n,p in [(3,3),(5,5)]:
        assert field(n,p)
        M=2**n-1
        known=set()
        for d in [2**i+1 for i in range(1,n)]+[2**(n//2)+3]:
            for a in [d,pow(d,-1,M)]:
                known.update((a<<i)%M for i in range(n))
        known.update(((-1)<<i)%M for i in range(n))
        apn={d for d in range(1,M+1) if len({derivative(x,d,n,p) for x in range(0,1<<n,2)})==2**(n-1)}
        assert known==apn
        print('Exact small field check',n,len(apn))

small()
skip={z for i in range(1,12) for z in (2**i-1,2**i+1,4**i-2**i+1)}
wanted=[(n,d) for n in range(29,71) if all(n%i for i in range(2,isqrt(n)+1)) for d in range(1,2048,2) if d not in skip]
seen=[]
with open("bounded.csv") as f:
    for r in DictReader(f):
        n,d,p,x,y=(int(r[k]) for k in ('n','d','p','x','y'))
        seen.append((n,d))
        assert field(n,p)
        assert 0<=x<2**n and 0<=y<2**n and (x^y)>1
        assert derivative(x,d,n,p)==derivative(y,d,n,p)
assert seen==wanted and len(wanted)==10000
print('Verified',len(wanted),'bounded-exponent collisions')
