"""Count simple critical values using the algebra F2[Y]/(G_m)."""
import csv,sys
from math import gcd
from pathlib import Path
from functools import lru_cache

def rank(xs):
    pivots={}
    for v in xs:
        while v:
            a=v.bit_length()
            if a not in pivots:
                pivots[a]=v
                break
            v ^= pivots[a]
    return len(pivots)

def numbers(m):
    g,h=0,1
    for _ in range(1,m):
        g,h=h,h^(g<<1)
    k=m//2
    assert h.bit_length()==k+1
    def y(x):
        return (x<<1) ^ (h if (x>>(k-1)) else 0)
    # Span of powers of T=Y^m. Build the first k powers by bit shifts.
    basis=[]
    x=1
    for _ in range(k):
        basis.append(x)
        for _ in range(m): x=y(x)
        if x==1: break
    a=rank(basis)
    u=2*a-rank(basis+[y(z) for z in basis])
    p=next(i for i in range(3,m+1,2) if m%i==0)
    return m,a,u,p,int(u>(m//p-1)//2)

def smallcheck(m):
    # Direct test when all m-th roots lie in a small binary field
    for e in range(2,14):
        if (2**e-1)%m==0:
            from collections import Counter
            def mul(x,y):
                z=0
                while y:
                    if y&1:z^=x
                    x<<=1
                    if x>>e:x^=poly
                    y>>=1
                return z
            for poly in range((1<<e)+1,2<<e,2):
                x=1;seen=set()
                while x and x not in seen:
                    seen.add(x);x=mul(x,2)
                if len(seen)==(1<<e)-1:break
            assert len(seen)==(1<<e)-1
            def power(x,d):
                a=1
                while d:
                    if d&1:a=mul(x,a)
                    x=mul(x,x);d>>=1
                return a
            g=power(2,((1<<e)-1)//m)
            c=Counter(power(1^power(g,j),2*m) for j in range(1,m//2+1))
            return len(c),sum(v==1 for v in c.values())

def main():
    rows=[numbers(m) for m in range(5,1024,2)]
    total=0
    for m,a,u,p,good in rows:
        if m<=127 and (s:=smallcheck(m)):
            assert s==(a,u)
            total+=1
    print('Direct field checks',total)
    print(len(rows),'tested,',sum(x[-1] for x in rows),'pass,',sum(x[2]==x[0]//2 for x in rows),'Sidon')
    print('misses',[(m,u) for m,a,u,p,g in rows if not g])
    if sys.argv[1:]==['build']:
        with open('critical.csv','w') as f:
            w=csv.writer(f)
            w.writerow(['m','distinct','unique','least_prime','pass'])
            w.writerows(rows)
    else:
        with open('critical.csv') as f:
            assert rows==[tuple(map(int,r.values())) for r in csv.DictReader(f)]
if __name__=='__main__':main()
