"""Check the two examples in goldexception.tex. Use python3 -B goldexception.py.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from itertools import combinations
from hunt import irreducible, verify

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def example(a,b,c,d,r,indices):
    A,C,E,D = a*a-2*b*b,c*c-2*d*d,a*c-2*b*d,a*d-b*c
    assert gcd(A,C,E,D) == 1
    h0,h = gcd(a-c,b-d),gcd(a-c,2*(b-d))
    assert abs(A+C-2*E)==7*h0*h
    n = ((A-E)//h,(E-C)//h,2*D//h)
    u = [i & -i for i in n]
    m = tuple(i//j for i,j in zip(n,u))
    assert all(i>1 for i in m)
    assert all(i%j and j%i for i,j in combinations(m,2))
    assert [r*i for i in sorted(m)]==[1+2**j for j in indices]
    l = [(e*x,e*y) for e,(x,y) in zip(u,[(c,2*d),(-a,-2*b),(d-b,c-a)])]
    w,z = map(sum,zip(*l))
    dets = [2*w*x-z*y for x,y in l]
    assert all(sum(s) for i in range(1,4) for s in combinations(dets,i))
    pairs = 1+r*(2**(gcd(*indices)-1)-1)
    print((A,C,E,D),h0,h,n,m,dets,pairs)
    return E,D


rows = [
    (7,3,96,38),
    (9,3,2,4),
    (11,5,256,22),
    (13,27,1933,5833),
    (17,9,74732,106382),
    (19,39,331534,115300),
    (23,33,2975508,754),
    (25,9,20981624,17161440),
    (29,5,26776572,16751816),
    (31,9,34482394,23404)
]

if __name__=="__main__":
    example(9,-1,-27,71,1,(2,4,8))
    a,b,c,d=53,-86,1867,-2807
    E,D=example(a,b,c,d,5,(6,10,14))
    product=1
    for n,t,x,y in rows:
        irreducible(n,t)
        p={9:3,25:5}.get(n,n)
        assert n in (p,p*p) and all(p%i for i in range(2,p))
        assert product%p
        product*=p
        M,rho=2**n-1,2**((n+1)//2)
        e=(a+b*rho)*pow(c+d*rho,-1,M)%M or M
        verify(n,t,e,x,y)
    bound=(E*E+2*D*D-1)//2
    assert product>=bound
    print("Verified product",product,"against bound",bound)
