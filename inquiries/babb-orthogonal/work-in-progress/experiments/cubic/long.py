from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "weights"))
from itertools import product
from functools import lru_cache
from collections import Counter
def plus(u,v):
    return tuple(x+y for x,y in zip(u,v))
def minus(u,v):
    return tuple(x-y for x,y in zip(u,v))
def half(x):
    return tuple(v//2 for v in x)
def simplex(k):
    return [tuple(c) for c in product(range(k+1),repeat=3) if sum(c)<=k]
Z=(0,0,0)
T=simplex(1)
def reductions(k,raw=False):
    # u,v,w = c_i+r_{i-1}-r_{i-2}, c_{i+1}-r_{i-1}, c_{i+2}
    L=simplex(k)
    V=list({minus(c,r) for c in L for r in T})
    U=list({plus(c,r) for c in V for r in T})
    choices=T if raw else [Z]
    @lru_cache(None)
    def steps(u):
        a=[]
        for r in T:
            x=plus(u,r)
            t=tuple(z%2 for z in x)
            if t in choices:
                y=half(plus(x,t))
                a.append((r,y))
        return tuple(a)
    @lru_cache(None)
    def succ(c):
        u,v,w=c
        return tuple((plus(v,r),minus(w,r),y) for r,y in steps(u))
    S={(u,v,w) for u in U for v in V for w in L}
    for i in range(80):
        N=set()
        for c in S:
            N.update(succ(c))
        assert N<=S
        if len(N)==len(S):break
        S=N
    ix={v:j for j,v in enumerate(sorted(S))}
    print(raw,'bound',i,len(S))
    A=[[ix[z] for z in succ(c)] for c in ix]
    return A,succ,ix

from triple import xor,pack,trans,bits
def krylov(A,b=0,step=1):
    W=[1<<i for i in range(len(A))]
    piv={}
    for i in range(b):
        W=[xor(W[x] for x in row) for row in A]
    while True:
        v=pack(W,len(A))
        j=1<<len(piv)
        while v:
            u=v.bit_length()
            if u not in piv:break
            z,t=piv[u]
            v^=z;j^=t
        if not v:
            print('minpol',len(piv),hex(j))
            return j
        piv[v.bit_length()]=(v,j)
        for i in range(step):
            W=[xor(W[x] for x in row) for row in A]
if __name__=='__main__':
    for raw in [False,True]:
        A,succ,ix=reductions(3,raw)
        j=krylov(A,0,1)
        j=krylov(A,0,3)
