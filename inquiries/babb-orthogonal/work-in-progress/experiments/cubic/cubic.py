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
    @lru_cache(None)
    def steps(u):
        for r in T:
            x=plus(u,r)
            t=tuple(z%2 for z in x)
            if t in T:
                y=half(plus(x,t))
                if y in L: yieldme=(r,y); yield yieldme
    S={(u,v,w) for u in U for v in V for w in L}
    print(k,len(L),len(U),len(V),len(S))
    # Filter states using exact recurrence, preserving cyclic words.
    tab={u:list(steps(u)) for u in U}
    for i in range(80):
        N=set()
        for u,v,w in S:
            for r,y in tab[u]:
                s=plus(v,r),minus(w,r),y
                N.add(s)
        if len(N)==len(S):break
        S=N
        print(i,len(S))
    while True:
        N={(u,v,w) for u,v,w in S if any((plus(v,r),minus(w,r),y) in S for r,y in tab[u])}
        if len(N)==len(S):break
        S=N
    print('retained',len(S))
    ix={v:i for i,v in enumerate(sorted(S))}
    N=[]
    for u,v,w in ix:
        a=0
        for r,y in tab[u]:
            s=(plus(v,r),minus(w,r),y)
            if s in ix:a^=1<<ix[s]
        N.append(a)
    from triple import rank,mul
    U,V=rank(N)
    print(len(U),len(V),sum(x.bit_count() for x in N))
    for k in range(16):
        U,V=rank(mul(V,U))
        print(k,len(V),sum(x.bit_count() for x in V))
    return S
if __name__=='__main__':reductions(3)
