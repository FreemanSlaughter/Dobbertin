#!/usr/bin/env python3
"""Arithmetic and local calculations for single.tex. Standard library only."""
from math import gcd, comb
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


def homogeneous(n, degrees, shifted):
    """Coefficients from Newton sums."""
    S = [sum(cnt*(d-shifted)**i for d,cnt in degrees) for i in range(n+1)]
    H = [1]
    for j in range(1,n+1):
        q,r = divmod(sum(S[i]*H[j-i] for i in range(1,j+1)),j)
        assert r==0
        H.append(q)
    return H


def betti():
    assert F(16,7)**5<2**6
    assert F(1125,8)**6<2**43 and F(20,9)**12<2**14
    seen=0
    for p,d,l in product((3,5,7,9),(1,2,3),range(1,5)):
        N=p*d*l
        for s in (l+1,2*l,3*l+1):
            degrees=[(2,2*p*d*s),(3,2*N)]
            k=sum(q for _,q in degrees)
            H=homogeneous(N,degrees,0)
            volume=2**(2*p*d*s)*3**(2*N)
            raw=sum(volume*sum((-1)**i*comb(k+j,i)*H[j-i]
                          for i in range(j+1))-(j>0)*(-1)**j
                    for j in range(N+1))
            H=homogeneous(N,degrees,1)
            even=volume*sum(H[N::-2])
            z=F(1,8)
            bound=z**(-N)*(3/(1-2*z))**(2*N)*(2/(1-z))**(2*p*d*s)
            assert raw==N%2+even and raw-1<=even<=bound
            assert bound**2<2**(p*d*(14*l+5*s))
            if p==3:
                z=F(1,10)
                bound=z**(-N)*(3/(1-2*z))**(2*N)*(2/(1-z))**(2*p*d*s)
                assert even<=bound and bound**2<2**(d*(43*l+14*s))
            seen+=1
    return seen


def mono(terms):
    table={}
    for key,power in terms:
        table[key]=table.get(key,0)+power
    return tuple(sorted(table.items()))


def cases():
    for p,d in ((3,1),(3,2),(5,2),(7,3),(9,2)):
        for l in (1,2,3,5):
            for u in sorted({1,l,l+1,2*l-1,2*l,2*l+1,3*l}):
                for k in (0,1,2,3):
                    if k==0 and u==2*l:
                        continue
                    yield p,d,l,u,k


def equation(p,d,l,u,k,i,j,b,eta):
    """k=0 denotes the positive case. For the expansion use exact
    representatives of each interval cut out by the powers of two."""
    a=d*(p-1)
    beta=d
    mod=p*d
    R=2**(u//l)*(1+F(u%l,2*l))
    if k:
        lam=4 if k==1 else 2
        W=(R-1)/(lam*R-1)
        target=R+W
        assert 0<W<1 and target==1+lam*R*W
        slots=[(0,0,1),(u,b,R),(u,b+a,R),(u+k*l,b+beta-k*eta,(2**k)*R)]
        operations=("1U","1UT","1T","1")
    else:
        lam=min(R,4)
        W=(3+R)/(lam-1)
        target=lam*W
        assert W>1 and target==3+R+W
        slots=[(0,0,1),(0,a,1),(l,beta-eta,2),(u,b,R)]
        operations=("1U","UT","T","1")
    entries=[]
    for shift,offset,wt in slots:
        g,y=divmod(i+shift,l)
        h=(j+offset+g*eta)%mod
        power=2**g
        entries.append([("1",0,()),("T",wt,((("x",y,h),power),)),
                        ("U",wt*W,((("h",y,h%d),power),)),
                        ("U",wt*W*lam,((("V",y,h),power),))])
    # Keep every V symbol formal, including the eventual reference zero.
    poly=set()
    for operation in operations:
        lists=[[e for e in row if e[0] in operation] for row in entries]
        for parts in product(*lists):
            term=mono(item for _,_,group in parts for item in group)
            poly.symmetric_difference_update({(sum(w for _,w,_ in parts),term)})
    assert min(w for w,x in poly)==target
    initial={x for w,x in poly if w==target}
    g,y=divmod(i+u,l)
    q=2**g
    h=(j+b+g*eta)%mod
    X=(("x",i,j),1)
    H=(("h",i,j%d),1)
    if k:
        want=[(X,(("h",y,h%d),q*lam))]
        for z in (h,(h+a)%mod):
            want.extend([(X,(("V",y,z),q)),(H,(("x",y,z),q))])
    else:
        want=[((("h",i,j%d),4),)] if R>4 else [((("h",y,h%d),q),)]
        for z in (j,(j+a)%mod):
            want.extend([((("V",i,z),1),),(H,(("x",i,z),1),
                        (("x",i,(j+beta)%mod),2),(("x",y,h),q))])
    assert initial=={mono(t) for t in want}, (slots,i,j)
    return q


def forms():
    by=[0]*4
    wraps=0
    for p,d,l,u,k in cases():
        for i in sorted({0,l-1}):
            for j in (0,d,p*d-1):
                q=equation(p,d,l,u,k,i,j,1+d,1)
                by[k]+=1
                wraps+=q>1
    return by,wraps


def cycles():
    count=short=long=0
    for p,d,l,u,k in cases():
        for b,eta in product(range(d),range(3)):
            remaining=set(product(range(l),range(d)))
            while remaining:
                v=start=min(remaining)
                mult=1
                L=0
                while v in remaining:
                    remaining.remove(v)
                    r,C=v
                    g,i=divmod(r+u,l)
                    v=i,(C+b+g*eta)%d
                    mult*=2**g
                    L+=1
                assert v==start and L*u%l==0 and mult==2**(L*u//l)>1
                if L==1:
                    short+=1
                    if not k and u<2*l:
                        assert mult==2
                    if not k and u>2*l:
                        assert (3+mult)%3!=0
                else:
                    long+=1
                count+=1
    return count,short,long


def rank(rows):
    seen={}
    for v in rows:
        while v and v&-v in seen:
            v^=seen[v&-v]
        if v:
            seen[v&-v]=v
    return len(seen)


def jacobians():
    count=0
    for p in range(3,34,2):
        for a in range(1,p):
            if gcd(a,p)>1:
                continue
            # At Q_j = 1 the normalization derivative is I+J in odd size.
            # In the separable case omit column zero as V reference.
            N=[(1<<j)^((1<<p)-1) for j in range(p)]
            D=[((1<<j)^(1<<((j+a)%p)))>>1 for j in range(p)]
            for j in range(p):
                assert rank(N[:j]+N[j+1:])==rank(D[:j]+D[j+1:])==p-1
                count+=1
    return count


if __name__=="__main__":
    print("Betti comparisons",betti())
    print("Initial forms by sign and k, wrapped moves",forms())
    print("Cycles, fixed classes, longer cycles",cycles())
    print("Differential checks",jacobians())
