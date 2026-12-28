"""Optional direct search. For each u, solve over the binary field for v and t."""
from math import isqrt

def cases():
    primes=[p for p in range(3, 151,2) if all(p%d for d in range(2,isqrt(p)+1))]
    for a in primes:
        for b in primes:
            if a<b and a*b<=4*(a+b)+14:
                yield a*b,a,b
import csv


def coprime(a,b):
    while a and b:
        if a.bit_length()<b.bit_length():
            a,b=b,a
        a ^= b << (a.bit_length()-b.bit_length())
    return (a or b) == 1


class Field:
    def __init__(self, n):
        self.n = n
        self.mask = (1<<n)-1
        self.spread = [sum(((x>>i)&1)<<(2*i) for i in range(8)).to_bytes(2,'little') for x in range(256)]
        for p in range(3,1<<n,2):
            if p.bit_count()%2:
                continue
            self.p = p
            self.bits = [i for i in range(p.bit_length()) if p>>i&1]
            if self.irreducible():
                return
        raise ValueError(n)

    def irreducible(self):
        z=2
        for k in range(1, self.n+1):
            z=self.frob(z,1)
            if k<self.n and (k<=12 or self.n%k==0) and not coprime(z^2, (1<<self.n)|self.p):
                return False
        return z==2

    def reduce(self,x):
        while x>self.mask:
            t=x>>self.n
            x &= self.mask
            for j in self.bits:
                x ^= t<<j
        return x

    def mul(self,x,y):
        p=0
        while x:
            p ^= y<<((x&-x).bit_length()-1)
            x &= x-1
        return self.reduce(p)

    def frob(self,x,a):
        for _ in range(a):
            x=self.reduce(int.from_bytes(b''.join(self.spread[z] for z in x.to_bytes((x.bit_length()+7)//8,'little')),'little'))
        return x

    def collision(self,a0,b):
        n=self.n
        e=[1<<i for i in range(n)]
        sq=[self.frob(x,a0) for x in e]
        generator=self.frob(2,b)
        f=[1]
        for _ in range(n-1):
            f.append(self.mul(generator,f[-1]))
        tcolumns=[(x^y)|((x^z)<<n) for x,y,z in zip(e,sq,f)]
        for u in range(2,1<<n,2):
            uu=self.frob(u,a0)
            uf=self.frob(u,b)
            vcolumns=[(self.mul(u,y)^self.mul(uu,x))|
                      ((self.mul(u,z)^self.reduce(uf<<i))<<n)
                      for i,(x,y,z) in enumerate(zip(e,sq,f))]
            piv={}
            for k,w in enumerate(tcolumns+vcolumns):
                tag=1<<k
                while w:
                    i=w.bit_length()
                    if i not in piv:
                        piv[i]=w,tag
                        break
                    w ^= piv[i][0]
                    tag ^= piv[i][1]
            w=1|(1<<n)
            z=0
            while w and w.bit_length() in piv:
                a,r=piv[w.bit_length()]
                w ^= a
                z ^= r
            if not w:
                t,v=z&self.mask,z>>n
                return t^u^v,t^u,t^v,t^1
        raise ValueError((n,b))


if __name__=='__main__':
    with open('regenerated.csv','w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow(['n','a','b','p','x1','x2','x3','x4'])
        K=None
        for n,a,b in cases():
            if K is None or K.n != n:
                K=Field(n)
            out.writerow([n,a,b,K.p,*K.collision(a,b)])
            f.flush()
