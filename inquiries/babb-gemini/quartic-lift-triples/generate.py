#!/usr/bin/env python3
"""Generate two determinant line witnesses per case by Newton interpolation."""
import csv
from math import gcd
from random import Random

if not __debug__:
    raise RuntimeError("Run without -O")


def mul(x,y):
    z=0
    while y:
        if y&1:
            z^=x
        x<<=1
        if x>=64:
            x^=67
        y>>=1
    return z


m=[[mul(i,j) for j in range(64)] for i in range(64)]
inv=[0]+[row.index(1) for row in m[1:]]
CASES=[(5,2,0),(5,2,3),(7,2,3),(7,2,4),(7,3,0),(7,3,2),(7,3,6),
       (9,3,6),(11,2,5),(11,2,6),(11,3,5),(11,3,7),(11,3,8),
       (13,3,9),(13,4,6)]


def matrix(n,b,c,v):
    """Matrix for the leading coefficient on the chart at infinity."""
    M=[]
    for i in range(n):
        j,k,h=(i+1)%n,(i+b)%n,(i+c)%n
        x,y,z,t=v[i],v[j],v[k],v[h]
        row=[0]*n
        q=m[t][t]
        row[i]=m[q][y^z]
        row[j]=m[q][x^z]
        row[k]=m[q][x^y]
        u=x^y^z
        r=m[x][y]^m[x][z]^m[y][z]
        s=m[x][m[y][z]]
        M.append(row[2:]+[q^r,m[q][u]^s])
    return M


def det(A):
    """Gaussian elimination in place, with signs trivial in characteristic two."""
    v=1
    for i in range(len(A)):
        for j in range(i,len(A)):
            if A[j][i]:
                A[i],A[j]=A[j],A[i]
                break
        else:
            return 0
        row=A[i]
        u=row[i]
        v=m[v][u]
        for j in range(i+1,len(A)):
            y=A[j]
            if y[i]:
                mul=m[m[y[i]][inv[u]]]
                for k in range(i+1,len(A)):
                    y[k]^=mul[row[k]]
    return v


def trim(p):
    while p and not p[-1]:
        p.pop()
    return p


def divmodp(P,Q):
    assert Q and Q[-1]
    P=P[:]
    k=len(P)-len(Q)
    V=[0]*(k+1)
    while len(P)>=len(Q):
        k=len(P)-len(Q)
        a=m[P[-1]][inv[Q[-1]]]
        V[k]=a
        mul=m[a]
        for j,y in enumerate(Q):
            P[k+j]^=mul[y]
        trim(P)
    return V,P


def gcdp(P,Q):
    while Q:
        P,Q=Q,divmodp(P,Q)[1]
    return P


def square(P,F):
    U=[0]*(2*len(P))
    for i,x in enumerate(P):
        U[2*i]=m[x][x]
    return divmodp(trim(U),F)[1]


def interp(vals):
    """Divided differences at consecutive integer labels in the binary field."""
    y=vals[:]
    for i in range(1,len(y)):
        for j in range(len(y)-1,i-1,-1):
            y[j]=m[y[j]^y[j-1]][inv[j^(j-i)]]
    p=[y[-1]]
    for j in range(len(y)-2,-1,-1):
        q=[0]+p
        for i,a in enumerate(p):
            q[i]^=m[a][j]
        q[0]^=y[j]
        p=q
    return trim(p)


def largefactor(F,bound):
    """Strip all factors with degree at most the specified bound."""
    f=F[:]
    x=[0,1]
    d=0
    while len(f)-1>bound:
        d+=1
        if 2*d>len(f)-1:
            return [m[inv[f[-1]]][c] for c in f]
        for _ in range(6):
            x=square(x,f)
        v=x[:]+[0,0]
        v[1]^=1
        trim(v)
        while True:
            g=gcdp(f,v)
            if len(g)<2:
                break
            f=divmodp(f,g)[0]
        x=divmodp(x,f)[1]
    return None


def code(v):
    return "".join(f"{x:02x}" for x in v)


def witness(n,b,c):
    rng=Random(123478)
    got={}
    for _ in range(100):
        x=[rng.randrange(64) for _ in range(n)]
        y=[rng.randrange(64) for _ in range(n)]
        values=[det(matrix(n,b,c,[i^m[j][z] for i,j in zip(x,y)]))
                for z in range(3*n)]
        f=interp(values)
        G=largefactor(f,(3*n-1)//2)
        if not G:
            continue
        r=len(G)-1
        H,rem=divmodp(f,G)
        assert not rem and H
        row=(n,b,c,r,code(x),code(y),code(G),code(H))
        for s in got:
            if gcd(r,s)==1:
                return got[s],row
        got[r]=row
    raise ArithmeticError((n,b,c))


if __name__=="__main__":
    with open("lines.csv","w",newline="") as target:
        out=csv.writer(target,lineterminator="\n")
        out.writerow(["p","b","c","degree","base","direction","factor","cofactor"])
        for case in CASES:
            rows=witness(*case)
            print(case, *(r[3] for r in rows))
            out.writerows(rows)
