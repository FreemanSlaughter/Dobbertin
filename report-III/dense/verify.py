"""Recompute shortest scores and verify derivative collisions using ordinary Python."""
import csv
from math import gcd, sqrt
from pathlib import Path
from functools import lru_cache

def load(file):
    with Path(__file__).with_name(file).open(newline='') as f:
        return [tuple(map(int, row)) for row in csv.reader(f)]

def orbit(x, n):
    M = (1 << n)-1
    return min((y << i) % M for y in (x,pow(x,-1,M)) for i in range(n))

def standard(n):
    M = (1 << n)-1
    d = set()
    for i in range(1,n):
        if gcd(i,n) == 1:
            d.update(((1 << i)+1, (1 << (2*i))-(1 << i)+1))
    t = n//2
    d.update(((1 << t)+3, (1 << (n-1))-1,
              (1 << t)+(1 << ((3*t+1)//2 if t%2 else t//2))-1))
    assert n in (37,41,43,47) and n%5
    return {orbit(x%M,n) for x in d}

def score(d,n):
    M = (1 << n)-1
    best = M*M
    for i in range(n):
        y = (d << i) % M
        # Continued fraction of y/M, reconstructed via its convergents.
        z,r = y,M
        a,b,c,f = 0,1,1,0
        while r:
            q,z,r = z//r,r,z%r
            a,b,c,f = b,a+q*b,f,c+q*f
            g = abs(f*y-b*M)
            if g%2 and f%2 and gcd(g,f)==1:
                best = min(best,g*f*max(g,f))
    assert 8*best**2 < M**3  # Legendre bound for every possible improvement
    return best

def rem(a,b):
    while a.bit_length()>=b.bit_length():
        a ^= b << (a.bit_length()-b.bit_length())
    return a

def mul(a,b,p):
    z=0
    while b:
        if b&1:
            z ^= a
        a <<= 1
        b >>= 1
    return rem(z,p)

def power(x,d,p):
    y=1
    for bit in bin(d)[2:]:
        y=mul(y,y,p)
        if bit == '1':
            y=mul(y,x,p)
    return y

@lru_cache(None)
def field(n,low):
    p=(1 << n)|low
    assert p.bit_length()==n+1
    # n prime, so all factors would have degree one or n.
    assert power(2,1 << n,p)==2 and rem(p,2) and rem(p,3)
    return p

samples = load("samples.csv")
collisions = load("collisions.csv")
assert len(samples)==len(collisions)==400
for n in (37,41,43,47):
    M=(1 << n)-1
    seen=set()
    known=standard(n)
    values=[]
    trials=[]
    for (m,d,a,b,u,s),(m2,low,d2,x,y,t) in zip(samples,collisions):
        assert m==m2 and d==d2
        if m!=n:
            continue
        assert orbit(d,n)==d and d not in seen|known
        seen.add(d)
        for v in (d,pow(d,-1,M)):
            assert n//3 <= v.bit_count() <= n-n//3
        assert (a-((d << u)*b))%M==0 and 0<=u<n
        assert b>0 and a%2 and b%2 and gcd(a,b)==1
        assert abs(a*b)*max(abs(a),b)==s==score(d,n)
        p=field(n,low)
        assert 0<=x<=M and 0<=y<=M and x^y>1
        assert power(x,d,p)^power(x^1,d,p)==power(y,d,p)^power(y^1,d,p)
        values.append(s)
        trials.append(t)
    assert len(seen)==100 and values==sorted(values,reverse=True)
    print(n,len(seen),min(values),max(values),
          'S/M^(3/2) = %.7f to %.7f' % (min(values)/M**1.5,max(values)/M**1.5),
          'S/sqrt(q) = %.4g to %.4g' % (min(values)/sqrt(M+1),max(values)/sqrt(M+1)),
          'max trials =',max(trials),'total trials =',sum(trials))
