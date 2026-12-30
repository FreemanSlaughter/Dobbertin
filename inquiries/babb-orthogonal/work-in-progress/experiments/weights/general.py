from itertools import product,combinations_with_replacement
from collections import defaultdict,Counter
from extemp import check
from functools import lru_cache
def alpha(name):
    x,y=check(name)
    return [(b,a,i,1-j) if name==2 else (a,b,i,1-j) for a,b,i,j in x+y]

def triple(name,cap):
    raw=alpha(name)
    L=name
    G=defaultdict(list)
    for i in range(cap+1):
        for zs in combinations_with_replacement(range(2*L),i):
            c=tuple(zs.count(x) for x in range(2*L))
            G[c[0],c[L]].append((i,c))
    def gen():
        for ((i,j,x,y),(k,l,r,s),(m,n,a,b)) in product(raw,repeat=3):
            for (p,q),items in G.items():
                u=(x+r+a+p)%2^1
                v=(y+s+b+q)%2^1
                z=(x+r+a+p)//2
                w=(y+s+b+q)//2
                if z+w>cap:continue
                for co,c in items:
                    if co+z+w<=cap:yield (i,k,m,c),(j,l,n,c[1:L]+(z,)+c[L+1:]+(w,)),u+2*v,z+w
    edges=list(gen())
    print('edges',len(edges))
    while True:
        a={i for i,*_ in edges};b={j for i,j,*_ in edges}
        V=a&b
        if V==a==b:break
        edges=[e for e in edges if e[0] in V and e[1] in V]
    print('reduced',len(edges),len(V))
    M=[defaultdict(list) for _ in range(4)]
    for i,j,x,w in edges:M[x][i].append((j,w))
    return M

def prod(M,w,cap,A=None,mod=None):
    if A is None:A=Counter({(i,i,0):1 for i in M[int(w[0])]})
    for s in w:
        B=Counter()
        for (i,u,c),v in A.items():
            for j,a in M[int(s)].get(u,()):
                if a+c<=cap:B[i,j,c+a]+=v
        A=B if mod is None else {e:v%mod for e,v in B.items() if v%mod}
    return A
def test(M,p,w,cap,K=60,mod=None):
    A=prod(M,p,cap,mod=mod)
    seen=[]
    for k in range(K):
        if A in seen:
            print(p,w,k,'period',k-seen.index(A))
            break
        seen.append(A)
        A=prod(M,w,cap,A,mod=mod)
    print('traces',[(len(A),sum(v for (i,j,c),v in A.items() if i==j and c==cap)) for A in seen][:20],flush=True)
if __name__=='__main__':
 for name,cap,words,rep in [
  (2,2,['00012210003'],'0003'),(2,3,['000100331'],'0003'),
  (1,2,['121201000','12111001000','11012021000','01102001220','01220','0110200122002','110200121201000'],'20')]:
    M=triple(name,cap)
    for p in words:test(M,p,rep,cap,K=180,mod=4)
