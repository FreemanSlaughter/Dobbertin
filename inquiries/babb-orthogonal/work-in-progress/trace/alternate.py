from itertools import product
from collections import Counter
from functools import lru_cache
import time
def vec(limit):
    return [s for s in product(range(limit+1), repeat=3) if sum(s)<=limit]
e=(0,0,0)
rset=vec(1)
cset=vec(3)
def add(*args):
    return tuple(map(sum, zip(*args)))
def run(both):
    allowable=tuple(rset) if both else (e,)
    @lru_cache(None)
    def pairs(c,r0,r1,s=e):
        # 2z = c + r + r1 - r0 + t + s
        pairs=[]
        for r,t in product(rset,allowable):
            u=tuple(a+b+d-v+h+f for a,b,d,v,h,f in zip(c,r,r1,r0,t,s))
            if all(v%2==0 for v in u):pairs.append((r,tuple(v//2 for v in u)))
        return pairs
    @lru_cache(None)
    def succ(q,s=e):
        i,j,k,r0,r1=q
        return tuple((j,k,y,r1,r) for r,y in pairs(i,r0,r1,s))
    S=set(product(cset,cset,cset,rset,rset))
    rounds=0
    while True:
        T={y for q in S for y in succ(q)}
        assert T<=S
        if S==T:break
        S=T
        rounds+=1
    print('State count',both,len(S),rounds)
    index={s:i for i,s in enumerate(sorted(S))}
    A=[[index[t] for t in succ(q)] for q in index]
    print('Edges',sum(map(len,A)))
    def xor(V):
        t=0
        for x in V:t^=x
        return t
    @lru_cache(None)
    def after(s,k):
        if k==0:return 1<<index[s]
        return xor(after(y,k-1) for y in succ(s))
    b=12+rounds
    W=list(range(len(index)))
    W=[1<<i for i in W]
    weights=[(1,2,3),(1,3,6)]
    pref={}
    for s in weights:
        pref[s]=[xor(after(y,b-1) for y in succ(q,s)) for q in index]
    def transpose(mat):
        out=[0]*len(mat)
        for i,x in enumerate(mat):
            while x:
                j=(x&-x).bit_length()-1
                out[j]|=1<<i
                x&=x-1
        return out
    P={s:transpose(mat) for s,mat in pref.items()}
    print('Prefix',b,[sum(row.bit_count() for row in mat) for mat in pref.values()])
    trs={}
    # N^j in row-major, using prefix transpose for trace.
    saves={}
    for j in range(112):
        for s in weights:trs[s,j+b]=sum((x&z).bit_count() for x,z in zip(P[s],W))%2
        if j<40:saves[j]=W
        if j>=72 and W==saves[j-72]:
            print('Exact matrix identity',j-72,j)
            for h in range(j+1,300):
                for s in weights:trs[s,h+b]=trs[s,h+b-72]
            break
        W=[xor(W[u] for u in row) for row in A]
    return trs
if __name__=='__main__':
    X=run(False);Y=run(True)
    for s in [(1,2,3),(1,3,6)]:
        ok={}
        for p,n in X:
            if p!=s or n%3==0 or ((s,n) not in Y):continue
            z=X[s,n]^Y[s,n]
            if n%24 in ok:
                assert ok[n%24]==z
            else:ok[n%24]=z
        print('Residues',s,sorted(i for i,h in ok.items() if h))
