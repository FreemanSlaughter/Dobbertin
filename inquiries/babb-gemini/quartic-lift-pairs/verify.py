#!/usr/bin/env python3
"""Arithmetic and local calculations for liftpairs.tex. Standard library only."""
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
    assert 9+F(6,5*3)<F(19,2) and F(12,5)<F(5,2)
    assert (14*F(216,5)**3)**2<2**41 and F(24,11)**6<2**7
    seen=0
    for p,d,l in product((3,5,7,9),(1,2,3),range(1,5)):
        N=p*d*l
        for s in sorted({1,l,2*l+1}):
            lists=[([(2,d*l+2*p*d*s),(3,3*N)],F(1,8),p*d*(19*l+5*s))]
            if p==3:
                lists.append(([(2,2*p*d*s),(3,N),(7,d*l)],
                              F(1,12),d*(41*l+14*s)))
            for degrees,z,threshold in lists:
                k=sum(cnt for _,cnt in degrees)
                volume=1
                bound=z**(-N)
                for a,b in degrees:
                    volume*=a**b
                    bound*=(a/(1-(a-1)*z))**b
                H=homogeneous(N,degrees,0)
                raw=sum(volume*sum((-1)**i*comb(k+j,i)*H[j-i]
                            for i in range(j+1))-(j>0)*(-1)**j
                        for j in range(N+1))
                H=homogeneous(N,degrees,1)
                even=volume*sum(H[N::-2])
                assert raw==N%2+even and raw-1<=even<=bound
                assert bound**2<2**threshold
                seen+=1
    return seen


def table():
    cases=[]
    for l,u,v in ((1,3,4),(2,1,4),(2,3,5)):
        s=max(u,v)
        cases.append((19*l+5*s,41*l+14*s))
    assert cases==[(39,97),(58,138),(63,152)]
    for h in range(9,305,2):
        W={0,1,(h-1)//2}
        for t,w in (((h+1)//2,2),((h+3)//2,(h+5)//2)):
            assert any({(i+j)%h for i in W}=={1,t,w} for j in (1,t,w))
    return cases


def shifts():
    count=ramified=0
    for p,d,l in product((3,5,9),(1,2,3,5),range(1,10)):
        for M in range(l+1,l+16):
            if gcd(l,M)!=1:
                continue
            n=p*d*M
            delta=pow(l,-1,M)
            eta=(l*delta-1)//M
            def site(i,j,r=0):
                z,i=divmod(i,l)
                return i,(j+z*eta)%(p*d),r+z
            def exp(i,j,r=0):
                return (i*delta+j*M+r)%n
            for i,j in product(range(l),range(p*d)):
                assert exp(*site(i+1,j))==(exp(i,j)+delta)%n
                assert exp(*site(i,j+1))==(exp(i,j)+M)%n
                x=(i,j,0)
                for _ in range(l):
                    a,b,c=x
                    x=site(a+M,b-delta,c)
                    assert exp(*x)==exp(i,j)
                assert x==(i,(j-1)%(p*d),M)
                count+=1
                ramified+=gcd(l,n)>1
    return count,ramified


def rank(binary):
    seen={}
    for x in binary:
        while x and (x&-x) in seen:
            x^=seen[x&-x]
        if x:
            seen[x&-x]=x
    return len(seen)



def roots(l):
    """Lower endpoints for 2^(i/l), with error at most 2^(-32)."""
    one=1<<32
    out=[]
    for i in range(l):
        a,b=one,2*one
        target=1<<(32*l+i)
        while b-a>1:
            j=(a+b)//2
            if j**l<=target:
                a=j
            else:
                b=j
        assert a**l<=target<(a+1)**l
        out.append(a)
    return out


def monomial(terms):
    data={}
    for a,n in terms:
        data[a]=data.get(a,0)+n
    return tuple(sorted(data.items()))


def initial(p,d,l,a,u,v,b,c,eta):
    """Expand all transformed monomials and compare actual weights."""
    a*=d
    m=p*d
    root=roots(l)
    offsets=((0,0),(0,a),(u,b),(v,c))
    H=(0,u,v)
    def slot(i,j,k):
        x,y=offsets[k]
        e,w=divmod(x+i,l)
        return (w,(j+y+eta*e)%m),1<<e
    def compare(term,scale,i):
        coeff=[0]*l
        for (kind,w,j),power in term:
            for h in H if kind else (0,):
                e,t=divmod(w+h,l)
                coeff[t]+=power<<e
        for h in H:
            e,t=divmod(i+h,l)
            coeff[t]-=scale<<e
        dot=sum(t*w for t,w in zip(root,coeff))
        if any(coeff):
            assert abs(dot)>sum(map(abs,coeff))
        return (dot>0)-(dot<0)
    def entries(i,j):
        vals=[slot(i,j,x) for x in range(4)]
        return [((r,)+site,n) for site,n in vals for r in (0,1)]
    tested=0
    for i,t in product(range(l),range(d)):
        polys=set()
        expected=set()
        for j in range(t,m,d):
            e=entries(i,j)
            f=set()
            for mask in range(1,16):
                f.symmetric_difference_update({monomial(e[2*k+1] for k in range(4)
                                                         if (mask>>k)&1)})
                f.symmetric_difference_update({monomial(e[2*k+((mask>>k)&1)] for k in range(4))})
            assert {term for term in f if compare(term,1,i)<=0}=={
                   monomial([e[1]]),monomial([e[3]])}
            polys.symmetric_difference_update(f)
            expected.symmetric_difference_update({monomial([e[1],e[3]]),
                monomial([e[1],e[2],e[4],e[6]]),monomial([e[0],e[3],e[4],e[6]])})
        assert len(expected)==3*p
        assert {term for term in polys if compare(term,2,i)<=0}==expected
        assert all(compare(term,2,i)==0 for term in expected)
        reduced=set()
        for term in expected:
            reduced.symmetric_difference_update({monomial(((k,w,j%d if k else j),n)
                                                             for (k,w,j),n in term)})
        assert len(reduced)==2*p+1
        tested+=1
    return tested


def local():
    tested=0
    for p,d,l in product((3,5,9),(1,3),range(1,6)):
        for a in (1,p-1):
            eta=(p+l)//2
            for u,v,b,c in [(1,1,1,1+d),(l,l,2,2+d),(l+2,l+2,1,1-d),
                             (l+1,2*l+3,0,1),(3*l,4*l,0,0)]:
                tested+=initial(p,d,l,a,u,v,b,c,eta)
    return tested


def welch():
    checked=0
    for p in (3,5,7,9,11,13):
        for a in range(1,p):
            if gcd(p,a)!=1:
                continue
            for b in range(p):
                rows=[]
                for i,j in product(range(2),range(p)):
                    x=(1<<(p*i+j))^(1<<(p*i+(j+a)%p))
                    if i==0:
                        x^=1<<(p+(j+b)%p)
                    rows.append(x)
                assert rank(rows)==2*p-1 and rank(rows+[1])==2*p
                assert rank(rows[:-1])==2*p-1
                assert all((x&((1<<p)-1)).bit_count()%2==0 for x in rows)
                # Quadratic part on the common first-layer kernel.
                # In the second layer only the wrapped one-step square survives.
                out=[]
                for i in (0,1):
                    z=0
                    for _ in range(p):
                        prod1,prod0=1,1
                        for h in (0,0,1,4):
                            r,t=divmod(i+h,2)
                            if t:
                                prod0=0
                            else:
                                prod0<<=(1<<r)
                                prod1^=prod1<<(1<<r)
                        z^=prod1^prod0^1
                    out.append(z&7)
                assert out==[4,4]
                checked+=1
    return checked


if __name__=="__main__":
    print("Split table",table())
    print("Betti comparisons",betti())
    print("Array shifts, nonunit cases",shifts())
    print("Initial forms",local())
    print("Welch tangent tests",welch())
