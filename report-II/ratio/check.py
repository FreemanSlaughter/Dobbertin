"""Direct four-point witnesses on the parametrized quadratic graph."""
from fields import irreducible, square
from math import gcd
from pathlib import Path
import csv, random
def field(n):
    mask=(1<<n)-1
    p=next(i for i in range(3,1<<n,2) if irreducible(i,n))
    terms=[i for i in range(p.bit_length()) if p>>i&1]
    def reduce(a):
        while a>mask:
            high=a>>n
            a &=mask
            for k in terms: a ^= high<<k
        return a
    def mul(x,y):
        a=0
        while y:
            b=y&-y
            a^=x<<(b.bit_length()-1)
            y^=b
        return reduce(a)
    def inv(x):
        y=(1<<n)+p; u,v=1,0
        while x!=1:
            if x.bit_length()<y.bit_length(): x,y,u,v=y,x,v,u
            k=x.bit_length()-y.bit_length()
            x^=y<<k
            u^=v<<k
        return reduce(u)
    def rot(a):
        z=[a]
        for i in range(n-1): z.append(reduce(square(z[-1])))
        return z
    # Compute trace of the polynomial basis via Newton sums.
    t=[1]
    for r in range(1,n):
        t.append(((r*(p>>(n-r)))+sum(t[r-j] for j in range(1,r) if (p>>(n-j))&1))&1)
    tm=sum(bit<<j for j,bit in enumerate(t))
    def tr(a):return (a&tm).bit_count()&1
    def solve(a,i):
        # For absolute trace zero, half trace solves b+b^sigma=a.
        v=rot(a)
        out=0
        for j in range(0,n,2):out^=v[(i*j)%n]
        return out
    return p,mul,inv,rot,tr,solve

def generate(limit=255):
    rng=random.Random(347)
    out=[]
    for n in range(9,limit+1,2):
        p,mul,inv,rot,tr,solve=field(n)
        print(n,flush=True)
        candidates=[]
        for i in range(1,n//2+1):
            if gcd(i,n)>1:continue
            for trial in range(1000):
                if trial==len(candidates): candidates.append(rot(rng.randrange(2,1<<n)))
                U=candidates[trial]
                u=U[0]
                y=U[i]; z=u^y
                A=inv(mul(z,y^U[2*i]))
                if tr(A) or tr(mul(A,y)) or not tr(mul(A,mul(y,y))):continue
                w=mul(z,solve(A,i))
                v=solve(w,i)
                t=solve(1^mul(u,w)^mul(z,v),i)
                out.append((n,i,p,t^u^v,t^u,t^v,t^1))
                break
            else: raise RuntimeError((n,i))
    return out

def verify(rows,limit=255):
    assert [(n,i) for n,i,*_ in rows]==[(n,i) for n in range(9,limit+1,2) for i in range(1,n//2+1) if gcd(n,i)==1]
    old=0
    for n,i,p,*xs in rows:
        if old!=n:
            pp,mul,_,rot,_,_=field(n)
            old=n
        assert p==pp and len(set(xs))==len(xs)==4 and all(0<=x<1<<n for x in xs)
        a=b=0
        for x in xs:
            X=rot(x)
            a^=mul(x,X[i])
            b^=mul(x,X[2*i])
        assert a==b==0
    print('Verified',len(rows),'direct witnesses')
if __name__=='__main__':
    path=Path(__file__).with_name('graph.csv')
    if not path.exists():
        rows=generate()
        with path.open('w') as f: csv.writer(f).writerows(rows)
    with path.open() as f: verify([tuple(map(int,r)) for r in csv.reader(f)])
