from functools import lru_cache
from itertools import product
from math import gcd
def check(n,f):
    q=1<<n
    M=q-1
    words=list(range(M))
    E=[]
    z=1
    for i in words:
        E.append(z)
        z*=2
        if z>=q:z ^= f
    assert len(set(E))==M and z==1
    logs={x:i for i,x in enumerate(E)}
    def prod(a,b):
        if not a or not b:return 0
        return E[(logs[a]+logs[b])%M]
    def tr(A):
        Z={}
        for i in range(len(next(iter(A))) if A else 0):
            Z={}
            for c,v in A.items():
                for j in words:
                    dest=c[:i]+(j,)+c[i+1:]
                    Z[dest]=Z.get(dest,0)^prod(E[(c[i]*j)%M],v)
            A={c:v for c,v in Z.items() if v}
        assert not A or set(A.values())=={1}
        return set(A)
    def F(i,u):
        v=1
        for a in i:v ^= E[(a*u)%M]
        return v
    def lit(i,p,q):
        m=len(i)
        if m==1:return (F(i,q)==0) != (F(i,1)==0)
        z=(F(i,p)==F(i,q)==0)
        if m==3:
            for k in range(3):
                z ^= i[k]==0 and i[(k+1)%3]==i[(k+2)%3]
        return z
    def mul(X,Y):
        Z=set()
        for i in X:
            for j in Y:
                m=tuple((x+y)%M for x,y in zip(i,j))
                if m in Z: Z.remove(m)
                else: Z.add(m)
        return Z
    def Fp(m,p):
        r=set()
        for i in range(m):
            r ^= {(0,)*i+(p,)+(0,)*(m-1-i)}
        return r^{(0,)*m}
    @lru_cache(None)
    def pm(m,p,l):
        # coefficients indexed by negative exponents
        Z={(0,)*m}
        for i in range(n):
            Z=mul(Z,Fp(m,(-p*(1<<(i*pow(l,-1,n)%n)))%M))
        return Z
    def supp(m,p,q,l):
        if m==1:return pm(m,q,l)^pm(m,1,l)
        Z=mul({(0,)*m}^pm(m,p,l),{(0,)*m}^pm(m,q,l))
        if m==3:
            # Add the repeated-input exceptions.
            for k in range(3):
                Z ^= {s for s in product(words,repeat=3) if (s[(k+1)%3]+s[(k+2)%3])%M==0}
        return Z
    def bad(p,q):
        if gcd(q,M)>1:return True
        d=(p*pow(q,-1,M))%M
        seen=set()
        for x in range(0,1<<n,2):
            y=(E[(logs[x]*d)%M] if x else 0)^E[(logs[x+1]*d)%M]
            if y in seen:return True
            seen.add(y)
        return False
    count=0
    for p,q in product(words,repeat=2):
        if n==5 and (p,q) not in [(20,1),(1,1),(0,1),(1,0),(0,0),(15,3)]:continue
        l=1+(p+q)%4
        while gcd(l,n)>1:l+=1
        hit=False
        for m in range(1,4):
            A={c:1 for c in product(words,repeat=m) if lit(c,p,q)}
            T=tr(A)
            R=supp(m,p,q,l)
            assert T==R,(n,m,p,q,l,T^R)
            hit|=bool(T)
        assert bad(p,q)==hit,(n,p,q)
        count+=1
    print(n,count)
    return count


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions must be enabled")
    assert sum(check(n, f) for n, f in [(2, 7), (3, 11), (4, 19), (5, 37)]) == 289
