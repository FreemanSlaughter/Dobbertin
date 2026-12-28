"""Verify collisions of the derivative of a cubic power, using only Python integers.
Usage: python3 verify.py jobs certificates.csv
"""
import sys
from math import isqrt
from itertools import zip_longest

if not __debug__:
    raise SystemExit("Run without -O or PYTHONOPTIMIZE")

def field(n,p):
    # f = T^n + p, n prime. Binary gcd with T^2+T and a Frobenius test suffice.
    assert n>=7 and all(n%d for d in range(2,isqrt(n)+1))
    assert 1<p<1<<n and p&1 and p.bit_count()%2==0
    mask=(1<<n)-1
    terms=[i for i in range(n) if p>>i&1]
    def mod(a):
        while a>>n:
            u=a>>n
            a&=mask
            for i in terms:
                a^=u<<i
        return a
    def mul(a,b):
        z=0
        while b:
            z ^= a<<((b&-b).bit_length()-1)
            b &= b-1
        return mod(z)
    # Insert zeros between bits to square a polynomial.
    w=1<<(n-1).bit_length()
    masks=[]
    i=w>>1
    while i:
        masks.append((i,((1<<(2*w))-1)//((1<<i)+1)))
        i>>=1
    def square(a):
        for i,m in masks:
            a=(a|(a<<i))&m
        return mod(a)
    F=[[1<<j for j in range(n)]]
    for i in range(n):
        F.append(list(map(square,F[-1])))
    assert F[n]==F[0]
    def diff(t,x):
        s=x
        row=F[t]
        while x:
            s^=row[(x&-x).bit_length()-1]
            x&=x-1
        return s
    return mul,diff

count=0
old=None
with open(sys.argv[1]) as jobs,open(sys.argv[2]) as certs:
    for job,line in zip_longest(jobs,certs):
        assert job and line
        a,p,b,c,x,y=line.strip().split(',')
        n,p,b,c,x=map(int,(a,p,b,c,x))
        y=int(y,16)
        assert tuple(map(int,job.split()))==(n,b,c)
        assert 0<b<c-b and b<n-c and c-b!=n-c
        if (n,p)!=old:
            mul,diff=field(n,p)
            old=n,p
        assert 1<x<1<<n and 0<=y<1<<n
        # D_f(y) = 1 + y + y^2 + u + v + uv for u=y^(2^b)+y, v=y^(2^c)+y.
        def derivative(y):
            u,v=diff(b,y),diff(c,y)
            return 1^y^mul(y,y)^u^v^mul(u,v)
        assert derivative(y)==derivative(x^y)
        count+=1
print("All",count,"derivative collisions verified. Largest prime",old[0])
