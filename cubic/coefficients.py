#!/usr/bin/env python3
"""Independent coefficient checks for second.tex over F_8192.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

These finite checks are not used in the proof.
"""
from math import lcm
from fractions import Fraction as Q
from collections import Counter

M = 8191
exp = [1]
for _ in range(M):
    a = exp[-1]<<1
    exp.append(a^0x201b if a>M else a)
assert exp.pop() == 1 and len(set(exp)) == M
log = {v:k for k,v in enumerate(exp)}


def prod(a,b):
    return exp[(log[a]+log[b])%M] if a and b else 0


def ratio(a,b):
    return exp[(log[a]-log[b])%M] if a else 0


def pow2(a,p):
    return exp[(p*log[a])%M] if a else 0


def two(a):
    a = Q(a)
    assert a and a.denominator%2
    return a.numerator & -a.numerator


class Poly:
    def __init__(self,c):
        self.c = {i:t for i,t in c.items() if t and i<=cut}

    def __getitem__(self,i):
        return self.c.get(i,0)

    def order(self):
        return min(self.c)

    def __add__(self,r):
        out = self.c.copy()
        for i,t in r.c.items():
            out[i] = out.get(i,0)^t
        return Poly(out)

    def scale(self,a):
        return Poly({i:prod(a,t) for i,t in self.c.items()})

    def __mul__(self,r):
        out = {}
        for i,t in self.c.items():
            for j,u in r.c.items():
                if i+j<=cut:
                    out[i+j] = out.get(i+j,0)^prod(t,u)
        return Poly(out)

    def frob(self,p):
        return Poly({i*p:pow2(t,p) for i,t in self.c.items()})

    def __pow__(self,a):
        assert self[0]==1
        mod = 1<<cut.bit_length()
        a = Q(a)
        k = a.numerator*pow(a.denominator,-1,mod)%mod
        out = one
        while k:
            power = k & -k
            out = out*self.frob(power)
            k -= power
        return out


def check(r,z,m):
    global cut, one
    r,z=Q(r),Q(z)
    w=r+1
    n,p=two(r),two(z)
    assert r!=z and n>=2 and w and z!=w and not (z==p*w and r==n*w)
    D=w*w-m*z*z
    alpha=((r*w-m*z*z)/D,z/D)
    beta=((w*w-m*r*z)/D,w*(r-z)/D)
    gamma=(w*(w-m*z)/D,w*(w-z)/D)
    if z==p*w:
        k=two(alpha[0])
        cut=n*two(r-n*w)+n if n==p else n*k+p
    elif z==n*r:
        cut=n*two(r-n*w)+p
    else:
        cut=max(p,n)+1
    if cut>1400:
        return 'skipped high order'
    common=lcm(r.denominator,z.denominator)
    def X(a):
        t=exp[int(common*a)%M]
        return ratio(t,t^1)
    A,B,C=map(X,(z,w,r))
    if len({A,B,C})<3:
        return 'skipped accidental coincidence'
    one=Poly({0:1})
    v=Poly({1:1})
    u=Poly({})
    def relative(E,ab):
        a,b=ab
        num=one+((one+u)**a*(one+v)**b+one).scale(E)
        den=(one+u.scale(A))**(-a)*(one+v.scale(B))**(-b)
        return num*den+one
    x,y=beta
    for _ in range(cut.bit_length()+1):
        cu=one+u
        au=one+u.scale(A)
        left=cu**(x-1)*(one+v)**y
        right=au**(x-1)*(one+v.scale(B))**y
        residual=one+(one+left*cu).scale(C)+right*au
        if not residual.c:
            break
        der=left.scale(C)+right.scale(A)
        norm=ratio(1,C^A)
        u=u+residual.scale(norm)*der.scale(norm)**(-1)
    assert not relative(C,beta).c
    F,G=relative(A,alpha),relative(B,gamma)
    if z==p*w:
        assert G.order()==n and G[n+1]
        assert F.order()==n*k and all(i%min(p,n*k)==0 for i in F.c)
        if n==p:
            h=two(r-n*w)
            H=F+G.frob(n)
            assert H.order()==n*h and H[n*h+n]
            return 'z=pw, n=p'
        if n>p:
            assert F[n*k+p]
            return 'z=pw, n>p'
        return 'z=pw, n<p'
    if p<=n:
        assert F.order()==p and F[p]==A^pow2(B,p)
        return 'p<=n' if p>1 else 'p=1'
    c=ratio(C^pow2(B,n),C^A)
    if not c:
        t=ratio(C^pow2(B,p),C^A)
        assert u.order()==p and u[p]==t
        assert F.order()==p and F[p+1]==0
        assert G[p]==B^pow2(B,p)^prod(B^A,t)
        assert G[p+1]==prod(prod(B,1^B),1^t)!=0
        return 'r=nw, p>n'
    if z==n*r:
        h=two(r-n*w)
        assert G[n]==prod(B^A,c) and G[n+1]==prod(prod(B,1^B),c)
        assert F.order()==n*h and all(i%p==0 for i in F.c)
        assert F[n*h]==prod(A^pow2(A,h),pow2(c,h))
        assert F[n*h+p]==prod(prod(A,1^A),prod(pow2(1^c,n),pow2(c,h)))
        if h==p:
            assert prod(F[n*h],pow2(G[n+1],p)) != prod(F[n*h+p],pow2(G[n],p))
            return 'z=nr, h=p'
        return 'z=nr, h<p' if h<p else 'z=nr, h>p'
    e=min(p,n*n)
    value=(A^pow2(B,p) if p==e else 0)^(prod(A^pow2(A,n),pow2(c,n)) if n*n==e else 0)
    assert F.order()==e and F[e]==value and all(i%e==0 for i in F.c)
    return 'p>n, ordinary'


def samples():
    for m in (2,4,16):
        for n in (2,4,8):
            for a in (-3,-1,1,3):
                for denominator in (1,3,5):
                    r=Q(n*a,denominator)
                    w=r+1
                    for p in (1,2,4,8,16,32,64):
                        for z in (Q(3*p,5),Q(-p),p*w):
                            if z!=w and z!=r and not (r==n*w and z==p*w):
                                yield r,z,m
                    if r!=n*w:
                        yield r,n*r,m


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled')
    counter=Counter()
    for r,z,m in sorted(set(samples())):
        try:
            counter[check(r,z,m)]+=1
        except Exception:
            print('Review',r,z,m)
            raise
    print('Cases',sum(counter.values()))
    for a,b in sorted(counter.items()):
        print(f'{b:5} {a}')
