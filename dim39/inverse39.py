"""Exact size of the inverse row missed by subgroup comparisons.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from array import array
from math import gcd
from pathlib import Path
import sys

M, P, R, beta = 2**39-1, 8191*121369, 553, 886479183


def mul(a,b):
    z = 0
    while b:
        if b & 1:
            z ^= a
        b >>= 1
        a <<= 1
        if a > M:
            a ^= (1<<39) | 17
    return z


def power(x,d):
    y = 1
    while d:
        if d & 1:
            y = mul(y,x)
        x = mul(x,x)
        d >>= 1
    return y


def pair(j,b=0):
    w = power(2,R*pow(beta,j,P))
    x = mul(w,power(w^1,M-1))
    return power(x,1<<b)


def derivative(x,d):
    return power(x,d)^power(x^1,d)


def find(file):
    seen={}
    vals=array('Q')
    with Path(file).open('rb') as f:
        vals.fromfile(f,100000)
    t=1
    for j,L in enumerate(vals):
        z=(2*L-R*t)%(P*7)
        a,u=min(((z<<i)%(P*7),i) for i in range(39))
        if a in seen:
            k,v=seen[a]
            return j,k,(v-u)%39
        seen[a]=j,u
        t=t*beta%P
    raise ValueError('no match in prefix')


def main():
    j,k,b=find(sys.argv[1]) if len(sys.argv)>1 else (11344,369,0)
    x,y=pair(j),pair(k,b)
    assert x^y>1
    hits=[]
    for s in range(1,R):
        if s%7 not in {3,5,6} or not s%79:
            continue
        d=P*((s+1)*pow(P,-1,R)%R)-1
        d%=M
        ok=derivative(x,d)==derivative(y,d)
        assert ok==(gcd(s-1,R)>1)
        if ok:
            hits.append((s,d))
    assert len(hits)==3
    print('labels',j,k,b,'inputs',x,y,'hits',hits)


if __name__=='__main__':
    main()
