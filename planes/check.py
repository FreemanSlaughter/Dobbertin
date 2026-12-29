"""Finite checks for the quartic two-plane calculation.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from fractions import Fraction as F
from itertools import product

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def p2(n):
    if n==0:
        return float("inf")
    return F(n.numerator & -n.numerator, n.denominator & -n.denominator)


def multiply(a,b,m):
    out=[F(0)]*4
    for i,x in enumerate(a):
        for j,y in enumerate(b):
            out[(i+j)%4]+=x*y*(m if i+j>=4 else 1)
    return out


def divide(a,b,m):
    cols=[multiply(b,[int(j==i) for i in range(4)],m) for j in range(4)]
    rows=[[*row,F(x)] for row,x in zip(zip(*cols),a)]
    for k in range(4):
        hit=next(i for i in range(k,4) if rows[i][k])
        rows[k], rows[hit]=rows[hit], rows[k]
        rows[k]=[v/rows[k][k] for v in rows[k]]
        for i in range(4):
            if i!=k:
                rows[i]=[x-rows[i][k]*y for x,y in zip(rows[i],rows[k])]
    ans=[row[-1] for row in rows]
    assert multiply(ans,b,m)==list(a)
    return ans


def check_planes():
    dyadic={F(i,2**j) for i in range(-6,7) for j in range(4)}
    numerator=(0,1,-1,0)
    counts=[0,0]
    for m in [2,8,32]:
        for v,r in product(dyadic,repeat=2):
            if not v and not r:
                continue
            a=divide(numerator,(v,r,0,0),m)
            assert a[2]*(v**4-m*r**4)==-v*v*(r+v)
            if [p2(c)==1 for c in a]!=[False,True,False,False] or min(map(p2,a))<1:
                continue
            assert p2(v)==p2(r)==1 and p2(a[0])>=m
            counts[0]+=1
        for v,t in product(dyadic,repeat=2):
            if not t:
                continue
            a=divide(numerator,(v,-1,0,t),m)
            N=v**4+4*m*t*v*v-m*(1-m*t*t)**2
            assert N*a[0]==-m*(m*t*t*(v+1)+t*v*v+v-1)
            assert N*a[3]==m*m*t**3+m*t*t*v-m*t-v*v+v
            if [p2(c)==1 for c in a]!=[False,True,False,False] or min(map(p2,a))<1:
                continue
            assert p2(v)==1 and p2(m*t*t)>1 and p2(m*t)>=2
            assert (p2(a[0])==m)==(p2(t)==1)
            y=divide((1,0,0,0),a,m)
            y0=(1-v-m*t)/(m-1)
            assert y==[y0,y0,y0+t,y0+t+v/m]
            counts[1]+=1
    print("Normalized plane samples",*counts)


def product_terms(*factors):
    terms={(0,0)}
    for a,b in factors:
        terms.symmetric_difference_update({(i+a,j+b) for i,j in terms})
    return terms


def check_conormal():
    # Clear the two denominators in (6), keeping both sides even when
    # the original denominator vanishes. Monomials use y^(1/m) as basis.
    count=0
    for m,v,t in product((2,8,32),range(-19,20,2),range(-19,20,2)):
        base=product_terms((1,0),(0,m))
        top=product_terms((v,0),(0,m*t))
        den=base^top
        num=base^{(i+1-v,j+m*(1-t)) for i,j in top}
        rhs={(i+1-v-t,j+m*(1-t)+1-v) for i,j in den}
        assert (num==rhs)==(v==t==1)
        assert bool(den)==bool(num)
        count+=1
    print("Laurent polynomial checks",count)


if __name__=="__main__":
    check_planes()
    check_conormal()
