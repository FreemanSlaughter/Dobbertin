"""Construct sample collisions by the quadratic tower in the proof.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'gold-cycles'))
from audit import direct
TAILS = [(9,95),(10,175),(17,45),(18,149),(23,349),(24,135),(29,245),(30,297),(31,317)]


def factors(x):
    d = 2
    while d*d<=x:
        if x%d==0:
            yield d
            while x%d==0:
                x //= d
        d += 1
    if x>1:
        yield x


def run(m,tail):
    n = 8*m
    s,Q = 1<<m,1<<(4*m)
    M,H = (1<<n)-1,s-1
    F = (1<<n) | tail
    total_norm = M//H

    def mul(x,y):
        t = 0
        while y:
            if y&1:
                t ^= x
            x <<= 1
            if x>M:
                x ^= F
            y >>= 1
        return t

    def power(x,e):
        t = 1
        while e:
            if e&1:
                t = mul(t,x)
            x = mul(x,x)
            e >>= 1
        return t

    def trace(x):
        t = x
        for _ in range(1,m):
            t = mul(t,t)^x
        assert t<=1
        return t

    def inv(x):
        assert x
        return power(x,M-1)

    # Linear elimination for X^2+X in the full field.
    basis = {}
    for i in range(n):
        x = 1<<i
        c = mul(x,x)^x
        while c:
            pivot = c.bit_length()
            if pivot not in basis:
                basis[pivot] = c,x
                break
            a,b = basis[pivot]
            c,x = c^a,x^b
    assert len(basis)==n-1

    def root(c):
        x = 0
        while c:
            a,b = basis[c.bit_length()]
            c,x = c^a,x^b
        return x

    primes = list(factors(H))
    for i in range(2,200):
        w = power(i,total_norm)
        if all(power(w,H//p)!=1 for p in primes):
            break
    else:
        raise AssertionError('No generator located')
    assert power(w,H)==1
    U = mul(w,inv(1^w))
    iw = inv(w)
    pool = []
    yrows = []
    for a in range(1,120):
        d = (Q>>1)+1+a*total_norm
        if gcd(d,M)!=3 or gcd(1+8*a,H)!=1:
            continue
        k = (1+2*a*((Q-1)//H))
        assert gcd(k,Q-1)==1
        C = power(w,(4*a*pow(1+8*a,-1,H))%H)
        if not pool:
            v,iv = w,iw
            for _ in range(150):
                V = mul(v,v)^v
                if trace(iv) and trace(mul(U,1^iv)) and trace(mul(U,V)):
                    pool.append((v,iv,V))
                v,iv = mul(v,w),mul(iv,iw)
        v,iv,V = next(row for row in pool if trace(mul(C,row[2])))
        T = mul(U,1^iv)
        z,t = root(iv),root(T)
        r = inv(z)^1
        p = mul(t,inv(z))
        y = mul(r,root(mul(p,inv(mul(r,r)))))
        assert power(y,Q)==y and power(y,s*s)==(y^r)
        P = power(y,total_norm//(Q+1))
        assert P==power(y^1,total_norm//(Q+1))==mul(T,v)
        D = mul(mul(y,y)^y^1,power(P,4*a))
        X = power(D,pow(k,-1,Q-1))
        x = root(X)
        assert power(x,Q)==(x^1)
        yrows.append((d,x,y))
        print(m,a,tail,x,y,flush=True)
        if len(yrows)==2:
            break
    assert len(yrows)==2
    # Independent carryless arithmetic and irreducibility test.
    direct(n,tail,yrows)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    print('m a tail x y')
    for args in TAILS:
        run(*args)
