"""Frobenius cycle certificates for the critical-value exceptions."""
import csv,sys
from math import isqrt

def degree(a):return a.bit_length()-1
def rem(a,b):
    d=degree(b)
    while (s:=degree(a)-d)>=0:a^=b<<s
    return a
def quotient(a,b):
    q=0
    while (s:=degree(a)-degree(b))>=0:
        a^=b<<s
        q^=1<<s
    assert not a
    return q
def gcd(a,b):
    while b:a,b=b,rem(a,b)
    return a
def mul(a,b):
    c=0
    while b:
        c^=a<<degree(b&-b)
        b&=b-1
    return c
def compose(p,f):
    x=0
    for i in range(degree(p),-1,-1):
        x=mul(x,f)^((p>>i)&1)
    return x
def irreducible(p):
    return degree(p)>0 and all(rem(p,g) for g in range(2,2<<(degree(p)//2)))
def G(m):
    a,b=0,1
    for i in range(2*m):a,b=b,b^(a<<1)
    assert degree(b)==m
    return b

spread=[sum(1<<(2*k) for k in range(8) if (v>>k)&1).to_bytes(2,'little') for v in range(256)]
def squarer(f):
    n=degree(f)
    basis=[0]
    for i in range(8):
        z=1<<(n+i)
        y=z^rem(z,f)
        basis.extend([t^y for t in basis])
    def sq(a):
        b=int.from_bytes(b''.join(map(spread.__getitem__,a.to_bytes((n+7)//8,'little'))),'little')
        while (j:=degree(b)-n)>=0:
            j=max(0,j-7)
            b^=basis[b>>(j+n)]<<j
        return b
    return sq

def cycles(m,p):
    assert irreducible(p)
    e=degree(p)
    f=compose(p,G(m))
    derivative=(f>>1)&((2**(2*((degree(f)+1)//2))-1)//3)
    if gcd(f,derivative)!=1:
        return []
    sq=squarer(f)
    x,i=2,1
    lengths=[]
    while 2*e*i<=degree(f):
        for _ in range(e):x=sq(x)
        a=gcd(f,x^2)
        if a!=1:
            assert degree(a)%(i*e)==0
            lengths.extend([i]*(degree(a)//(i*e)))
            f=quotient(f,a)
            if f==1:break
            x=rem(x,f)
            sq=squarer(f)
        i+=1
    if degree(f)>0:
        assert degree(f)%e==0
        lengths.append(degree(f)//e)
    assert sum(lengths)==m
    return lengths

def prime(z):
    return z>=2 and all(z%i for i in range(2,isqrt(z)+1))
def candidate(m,p):
    L=cycles(m,p)
    for j in L:
        if prime(j) and j<=m-3 and sum(k%j==0 for k in L)==1:
            return (m,p,j,' '.join(map(str,L)))
    return None

def main():
    with open('critical.csv') as f:
        cases=[int(row['m']) for row in csv.DictReader(f) if row["pass"]=="0" and ((int(row["m"])+1)&int(row["m"]))!=0]
    if sys.argv[1:]==['build']:
        with open('cycles.csv','w') as out:
            w=csv.writer(out)
            w.writerow(['m','p','prime','cycles'])
            for m in cases:
                for p in range(2,256):
                    if not irreducible(p):continue
                    data=candidate(m,p)
                    if data:
                        w.writerow(data);out.flush()
                        print(*data,flush=True);break
                else:print('no certificate',m,flush=True)
    else:
        with open('cycles.csv') as f:
            rows=list(csv.DictReader(f))
        assert sorted(int(r['m']) for r in rows)==cases
        for r in rows:
            assert tuple(map(str,candidate(int(r['m']),int(r['p']))))==tuple(r.values())
        print(len(cases),'Frobenius cycle certificates verified')
if __name__=='__main__': main()
