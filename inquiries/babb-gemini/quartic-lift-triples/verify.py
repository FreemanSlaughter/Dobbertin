#!/usr/bin/env python3
"""Independent certificates for triples.tex. Standard library only."""
import csv
from math import gcd
from itertools import product

if not __debug__:
    raise RuntimeError("Run without -O")


DEGREES = {
    (5,2,0):(9,10), (5,2,3):(10,11),
    (7,2,3):(14,13), (7,2,4):(15,13),
    (7,3,0):(15,11), (7,3,2):(11,12), (7,3,6):(18,13),
    (9,3,6):(15,16),
    (11,2,5):(27,26), (11,2,6):(27,26),
    (11,3,5):(31,25), (11,3,7):(31,20), (11,3,8):(24,23),
    (13,3,9):(35,22), (13,4,6):(26,25),
}
CASES=set(DEGREES)|{(5,2,1),(7,2,1)}


# The 63 different powers prove that the chosen binary quotient is a field.
E=[]
L=[-1]*64
x=1
for i in range(63):
    assert x and L[x]==-1
    E.append(x)
    L[x]=i
    x*=2
    if x>=64:
        x^=67
assert x==1 and min(L[1:])==0
P=[[E[(L[i]+L[j])%63] if i*j else 0 for j in range(64)] for i in range(64)]


def trim(f):
    while f and f[-1]==0:
        f.pop()
    return f


def reduce(f,g):
    f=f[:]
    while len(f)>=len(g):
        q=P[E[(L[f[-1]]-L[g[-1]])%63]]
        h=len(f)-len(g)
        for i,a in enumerate(g):
            f[h+i]^=q[a]
        trim(f)
    return f


def coprime(f,g):
    while g:
        f,g=g,reduce(f,g)
    return len(f)==1


def irreducible(f):
    d=len(f)-1
    assert d>1 and f[-1]==1
    X=[0,1]
    value=X
    for j in range(1,d+1):
        for _ in range(6):
            squared=[0]*(2*len(value)-1)
            for i,c in enumerate(value):
                squared[i+i]=P[c][c]
            value=reduce(squared,f)
        if j<=d//2:
            diff=value+[0,0]
            diff[1]^=1
            assert coprime(f,trim(diff))
    assert value==X


def evaluate(f,x):
    a=0
    for c in reversed(f):
        a=P[a][x]^c
    return a


def decode(data):
    out=list(bytes.fromhex(data))
    assert out and max(out)<64 and bytes(out).hex()==data
    return out


def determinant(matrix):
    """In characteristic two signs disappear. Accumulate by sets of columns."""
    cur={0:1}
    for row in matrix:
        nxt={}
        for j,t in enumerate(row):
            if t:
                bit=1<<j
                for used,val in cur.items():
                    if not used&bit and val:
                        k=used|bit
                        nxt[k]=nxt.get(k,0)^P[t][val]
        cur=nxt
    return cur.get((1<<len(matrix))-1,0)


def chart(v,A,B,U,indices):
    """Compute z^5 times the unsimplified incidence modulo z^4."""
    out=[0]*4
    for side,translate in product(range(2),repeat=2):
        f=[1,0,0,0]
        for j in indices:
            a=v[j]
            b=translate^(A^P[B][a] if side else 0)
            c=U[j] if side else 0
            f=[P[a][f[0]],P[a][f[1]]^P[b][f[0]],
               P[a][f[2]]^P[b][f[1]]^P[c][f[0]],
               P[a][f[3]]^P[b][f[2]]^P[c][f[1]]]
        out=[a^b for a,b in zip(out,f)]
    assert out[:3]==[0,0,0]
    return out[3]


def matrix(p,b,c,v,z):
    out=[]
    A,B=z^21,z^35
    U=[0,0]+[E[(i+z)%63] for i in range(2,p)]
    abc=U[2:]+[A^P[A][A],B]
    for i in range(p):
        I=(i,(i+1)%p,(i+b)%p)
        h=(i+c)%p
        a1,a2,a3=0,0,1
        for j in I:
            a2^=P[a1][v[j]]
            a1^=v[j]
            a3=P[a3][v[j]]
        sq=P[v[h]][v[h]]
        row=[(P[sq][a1^v[j]] if j in I else 0) for j in range(2,p)]
        row.extend((sq^a2,P[sq][a1]^a3))
        answer=0
        for x,y in zip(row,abc):
            answer^=P[x][y]
        assert answer==chart(v,A,B,U,I+(h,h))
        out.append(row)
    return out


def lines():
    got={}
    total=0
    with open("lines.csv",newline="") as source:
        rows=csv.reader(source)
        assert next(rows)==["p","b","c","degree","base","direction","factor","cofactor"]
        for row in rows:
            p,b,c,r=map(int,row[:4])
            key=p,b,c
            x,y,g,h=map(decode,row[4:])
            assert key in CASES and len(x)==len(y)==p
            D=3*p-1
            assert len(g)==r+1 and r*2>D and h[-1] and len(h)-1+r<=D
            irreducible(g)
            got.setdefault(key,[]).append(r)
            assert D<64
            for z in range(D+1):
                v=[a^P[z][b] for a,b in zip(x,y)]
                M=matrix(p,b,c,v,z)
                assert determinant(M)==P[evaluate(g,z)][evaluate(h,z)]
                total+=1
    assert {a:tuple(v) for a,v in got.items()}==DEGREES
    assert all(gcd(*v)==1 for v in got.values())
    return len(got)*2,total


def rank(rows):
    cols={}
    for row in rows:
        row=row[:]
        while any(row):
            i=next(k for k,x in enumerate(row) if x)
            if i not in cols:
                cols[i]=[P[E[-L[row[i]]%63]][a] for a in row]
                break
            row=[x^P[row[i]][y] for x,y in zip(row,cols[i])]
    return len(cols)


def derivative(x):
    p=len(x)
    rows=[]
    for i in range(p):
        I=((i-1)%p,i,i,i,(i+1)%p)
        row=[0]*p
        val=0
        for bit in (0,1):
            q=1
            for j in I:
                q=P[q][x[j]^bit]
            val^=q
            for t,j in enumerate(I):
                q=1
                for s,k in enumerate(I):
                    if s!=t:
                        q=P[q][x[k]^bit]
                row[j]^=q
        assert val==0
        rows.append(row)
    return rows


def smooth(x,y):
    assert x!=y and x!=[t^1 for t in y]
    assert rank([r+s for r,s in zip(derivative(x),derivative(y))])==len(x)


def line(i,eps,t):
    L=[t,eps,eps^1,eps,eps^1]
    i%=5
    return L[-i:]+L[:-i]


def five():
    count=0
    for i,a,b in product(range(5),range(2),range(2)):
        x=line(i,a,a)
        assert x==line(i+1,a^1,a)
        y=line(i+3,b,b)
        assert y==line(i+4,b^1,b)
        for t in range(2,64):
            smooth(x,line(i+3,b,t))
            smooth(line(i+1,a^1,t),y)
            count+=2
    return count


def seven():
    x=list(map(int,"1001001"))
    y=list(map(int,"1001101"))
    target=x[1:]+x[:1]+y[1:]+y[:1]
    smooth(x,y)
    path=[2,0,5,3,11,9,7,12]
    for j in path:
        for t in range(64):
            w=x+y
            w[j]=t
            derivative(w[:7])
            derivative(w[7:])
        if j<7:
            x[j]^=1
        else:
            y[j-7]^=1
        smooth(x,y)
    assert target==x+y
    return len(path)+1


def constants():
    assert len(CASES)==17
    relabelled=0
    for p,b,c in CASES:
        assert p>=5 and 1<b<p and 0<=c<p
        M=4**p
        assert M*M>=2*(p+1) and 2*(1<<(8*p+1))>3*M**4
        for r,s in product(range(p),repeat=2):
            if gcd(r,p)>1:
                continue
            a=[(r*j+s)%p for j in (0,1,b,c)]
            assert len(set(a[:3]))==3
            assert len({(r*i-s)%p for i in range(p)})==p
            for i in range(p):
                assert [(r*i-s+t)%p for t in a]==[r*(i+j)%p for j in (0,1,b,c)]
            relabelled+=1
    return relabelled


if __name__=="__main__":
    print("Affine relabellings",constants())
    print("Lines and determinant evaluations",lines())
    print("Five-site tangent checks",five())
    print("Seven-site smooth vertices",seven())
