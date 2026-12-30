from itertools import combinations, product
from functools import lru_cache

def bits(x):
    while x:
        t=x&-x
        yield t.bit_length()-1
        x-=t

def xor(values):
    z=0
    for x in values:z^=x
    return z

def mul(X,Y):
    return [xor(Y[i] for i in bits(x)) for x in X]

def rank(X):
    piv={}
    V=[];U=[]
    for a in X:
        r=a;v=0
        while r:
            b=r.bit_length()-1
            if b not in piv:
                v^=1<<len(V)
                piv[b]=(r,1<<len(V))
                V.append(r)
                break
            f,g=piv[b];r^=f;v^=g
        U.append(v)
    assert mul(U,V)==X
    return U,V

def mon(a):
    return [(0,0,0),(a,0,0),(0,a,0),(0,0,a)]
def add(c,e):
    return tuple(x+y for x,y in zip(c,e))
def terms(a):
    return [add(e,f) for e in mon(a[0]) for f in mon(a[1])] if len(a)==2 else mon(a[0])
def graph(a,p):
    D=sum(a)
    state=[c for c in product(range(1,D-1),repeat=3) if sum(c)<=D]
    idx={v:i for i,v in enumerate(state)}
    def step(c):
        for e in terms(a):
            z=add(c,e)
            if not any(x%2 for x in z):yield tuple(x//2 for x in z)
    @lru_cache(None)
    def path(c,k):
        if k==0:return 1<<idx[c]
        return xor(path(u,k-1) for u in step(c))
    N=[path(c,1) for c in state]
    R=[1<<i for i in range(len(N))]
    for i in range(p):
        R=mul(R,N)
    U,V=rank(R)
    C=mul(rankLeft(U),mul(N,U))
    assert mul(C,V)==mul(V,N)
    print(a,len(N),len(C))
    def d(s,j):
        assert sum(s)<1<<j
        return mul(mul(V,[path(add(c,s),j) for c in state]),U)
    return N,U,V,C,d

def rankLeft(U):
    # right expression coordinates: (VU^-1)
    X=U[:]
    Y=[1<<i for i in range(len(X))]
    for i in range(len(U) and max(x.bit_length() for x in U)):
        k=next(q for q in range(i,len(U)) if (X[q]>>i)&1)
        X[i],X[k]=X[k],X[i]
        Y[i],Y[k]=Y[k],Y[i]
        for j in range(len(U)):
            if j!=i and (X[j]>>i)&1:X[j]^=X[i];Y[j]^=Y[i]
    return Y[:len(U) and max(x.bit_length() for x in U)]

def trans(R):
    r=[0]*len(R)
    for i,x in enumerate(R):
        for b in bits(x): r[b]|=1<<i
    return r

def compute(a,b,p=10,l=5):
    each=[graph(coeffs,p) for coeffs in ([a],[b],[a,b])]
    d=sum(len(g[3]) for g in each)
    off=0 if (p+l)%2 else 1
    print('rank',d,'n0',p+l+off)
    seqs=[]
    for _,_,_,C,_ in each:
        A=[1<<i for i in range(len(C))] if off==0 else C
        B=mul(C,C)
        vec=[]
        for j in range(d+1):
            vec.append(pack(trans(A),len(A)))
            A=mul(A,B)
        seqs.append(vec)
    def series(s):
        z=0
        for (_,_,_,C,d),se in zip(each,seqs):
            coeff=pack(d(s,l),len(C))
            z^=sum((((coeff&w).bit_count()&1)<<i) for i,w in enumerate(se))
        return z
    tar=(1<<(d+1))-1
    piv={}
    seen=[]
    for s in combinations(range(1,1<<l),3):
        if sum(s)>=1<<l:continue
        z=series(s)
        if z:
            if len(seen)<6:print(s,bin(z)[2:][:72],z.bit_count())
            v=1<<len(seen);seen.append(s)
            while z:
                j=z.bit_length()-1
                if j not in piv:
                    piv[j]=(z,v);break
                a,b=piv[j];z^=a;v^=b
            r=tar;t=0
            while r:
                j=r.bit_length()-1
                if j not in piv:break
                a,b=piv[j];r^=a;t^=b
            if r==0:
                print('done',len(seen),len(piv),[seen[i] for i in bits(t)])
                break
    else:print('rank',len(piv),'insufficient')
def pack(X,z):
    return sum(x<<(i*z) for i,x in enumerate(X))

if __name__=='__main__':compute(3,13)
