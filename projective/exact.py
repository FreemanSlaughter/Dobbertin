#!/usr/bin/env python3
"""Exact ordered secant degree for primitive irrational quadratic ratios."""
from functools import cmp_to_key
from itertools import combinations
from math import gcd
import sys


def det(v,z):
    return v[0]*z[1]-v[1]*z[0]


def angle(v,z):
    left=lambda x:(x[1],x[0]) < (0,0)
    return left(v)-left(z) if left(v)!=left(z) else -det(v,z)


def ordered_degree(a,b,c,d,sector=1):
    u=[(a,b),(2*b,a),(c,d),(2*d,c)]
    r=[(c,2*d),(d,c),(-a,-2*b),(-b,-a)]
    assert a%2 and c%2 and a*d!=b*c
    assert gcd(*(det(v,z) for v,z in combinations(u,2)))==1
    # The generic direction is w=(1,epsilon) in one of four quadrants,
    # where epsilon is a signed positive infinitesimal.
    def side(v):
        return ((-v[1] if sector&1 else v[1]) if v[1] else
                (v[0] if sector&2 else -v[0]))
    def bracket(v,z,den=1):
        m=det(v,z)
        if side(v)*m>0 and side(z)*m<0:
            assert abs(m)%den==0
            return abs(m)//den
        return 0
    def combine(weights):
        return tuple(sum(e*r[i][j] for i,e in enumerate(weights)) for j in (0,1))

    normals=[]
    for x,y in u:
        g=gcd(x,y)
        normals.extend([(y//g,-x//g),(-y//g,x//g)])
    normals.sort(key=cmp_to_key(angle))
    val={v:combine([min(0,v[0]*x+v[1]*y) for x,y in u]) for v in normals}
    degree=0
    for v,z in zip(normals,normals[1:]+normals[:1]):
        degree+=bracket(val[v],val[z],abs(det(v,z)))
        for i,(x,y) in enumerate(u):
            if v[0]*x+v[1]*y==0:
                degree+=gcd(x,y)*bracket(val[v],r[i])

    count={}
    for size in (4,3,2):
        for S in map(frozenset,combinations(range(4),size)):
            j=gcd(*(det(u[i],u[k]) for i,k in combinations(S,2)))
            count[S]=j//(j&-j)-sum(count[T] for T in count if S<T)
            assert count[S]>=0
            if not count[S]:
                continue
            W=combine([i in S for i in range(4)])
            ends={i:W for i in S}
            subtotal=0
            for i,k in combinations(S,2):
                h=abs(det(u[i],u[k]))
                m=h&-h
                if m>1:
                    Z=tuple(W[t]+(m-1)*(r[i][t]+r[k][t]) for t in (0,1))
                    subtotal+=bracket(W,Z,m-1)
                    ends[i]=ends[k]=Z
            subtotal+=sum(bracket(ends[i],r[i]) for i in S)
            degree+=count[S]*subtotal
    assert degree>0 and degree%2==0
    return degree


def test():
    n=0
    for a in range(-9,10,2):
        for b in range(-9,10):
            for c in range(1,10,2):
                for d in range(-c//2+1,c//2+1):
                    A,C=a*a-2*b*b,c*c-2*d*d
                    E,D=a*c-2*b*d,a*d-b*c
                    if not D or gcd(A,C,E,D)!=1:
                        continue
                    value=ordered_degree(a,b,c,d)
                    assert all(value==ordered_degree(a,b,c,d,j) for j in (0,2,3))
                    if (a>0 if A>0 else b>0):
                        assert value<=E*E+2*D*D-1
                    else:
                        assert value==2*(abs(A*C)+max(E*E,2*D*D))
                    n+=1
    print(f'All checks passed for {n} tuples in four sectors.')


if __name__=='__main__':
    if len(sys.argv)==1:
        test()
    else:
        print(ordered_degree(*map(int,sys.argv[1:])))
