"""Finite checks of the packet permutations and leading tangent equations.
Run with Python 3.10 or later and assertions enabled.
"""
from itertools import product
from functools import reduce
from operator import xor
from math import gcd
from random import Random

if not __debug__:
    raise SystemExit("Assertions are required")

def packet():
    for v in range(1,15):
        M = (1<<v)-1
        for j in range(1,v+1):
            def rotate(c):
                return ((c << j) & M) | (c >> (v-j))
            assert sum(rotate(c) == c for c in range(M+1)) == 2**gcd(v,j)
            if j==1 and v%2==0:
                assert rotate(M//3) == M ^ (M//3)
            if j==2 and v%4==0:
                assert rotate(M//5) == M ^ (M//5)
        if v>=3 and v%4:
            p=next(p for p in range(3,v+1,2) if v%p==0)
            c=M//((1<<p)-1)
            assert (c<<p)%M==c and (c<<1)%M!=c

# Arithmetic of F_256 with x^8+x^4+x^3+x+1.
def mul(a,b):
    t=0
    while b:
        if b&1:
            t ^= a
        b>>=1
        a<<=1
        if a&256:
            a ^= 0x11b
    return t

T=[[mul(a,b) for b in range(256)] for a in range(256)]
inv=[0]+[T[a].index(1) for a in range(1,256)]
def square(x):
    return T[x][x]

def tangent(mu,alpha):
    r=len(mu)-1
    def Z(i,h):
        return reduce(xor,(h[j] for j in range(i,r+1) if mu[j-i]))
    a=[Z(i,alpha) for i in range(r+1)]
    if not all(a):
        return None
    h=[0]*(r+1)
    h[r-1]=alpha[r-1]
    for i in reversed(range(r-1)):
        coeff=T[alpha[i]^a[i+2]][Z(i+2,h)]
        cross=Z(i+2,[T[d][e] for d,e in zip(alpha,h)])
        h[i]=T[coeff^cross][inv[a[i+2]]]
    return T[Z(0,h)][inv[a[0]]],T[Z(1,h)][inv[a[1]]]

def test_tangent():
    # Check the fractional linear function F0 and the nonvanishing F1
    # for every admissible odd-digit mask up to order eleven.
    count=0
    rng=Random(193)
    for ell in range(3,12):
        for tail in product(range(2),repeat=ell-1):
            mu=(1,)+tail
            if not any(mu[1:ell-1:2]):
                continue
            for _ in range(40):
                alpha=[rng.randrange(1,256) for j in range(ell)]
                d=tangent(mu,alpha)
                alpha[0]=alpha[0]%255+1
                e=tangent(mu,alpha)
                if d and e and d[1] and d[0]!=e[0]:
                    assert d[1]==e[1]
                    count+=1
                    break
            else:
                raise AssertionError(mu)
    return count

def test_poles():
    roots=[a for a in range(256) if square(a)^a==1]
    assert len(roots)==2
    for b in range(1,256):
        # All four reduced differences in the even-order case.
        pairs=[(x,y) for y in (0,1) for x in range(256)
               if square(x)==T[b][x]^T[b^1][y]]
        assert len(pairs)==4
        assert {(y,T[x^y][inv[b]]^y) for x,y in pairs}==set(product(range(2),repeat=2))
    pairs=[(x,square(x)) for x in [0,1]+roots]
    assert {tuple(T[a][x]^T[square(a)][y] for a in roots)
            for x,y in pairs}==set(product(range(2),repeat=2))

if __name__=="__main__":
    packet()
    print('Binary shifts and complements through length 14 passed.')
    print('Odd-digit tangent checks through order 11:',test_tangent())
    test_poles()
    print('Both pole tests passed over the field of order 256.')
