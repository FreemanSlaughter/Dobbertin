"""Direct check of derivative collisions using polynomial binary coefficients."""
import csv,sys

def prime(n):
    return all(n%k for k in range(2,n) if k*k<=n)

def field(n,p):
    assert p%2 and p.bit_count()%2==0 and 0<p<(1<<n)
    lo=(1<<n)-1
    offsets=[j for j in range(p.bit_length()) if (p>>j)&1]
    def reduce(z):
        while z>lo:
            hi=z>>n
            z &=lo
            for i in offsets:z^=hi<<i
        return z
    def mul(x,y):
        v=0
        while y:
            v^=x<<((y&-y).bit_length()-1)
            y&=y-1
        return reduce(v)
    def sq(x):
        return reduce(sum((1<<(2*i)) for i in range(x.bit_length()) if (x>>i)&1))
    # Iterate Frobenius on the polynomial generator. For prime n, absence of
    # roots in F2 and X^(2^n)=X modulo the polynomial imply irreducibility.
    x=2;F=[]
    for i in range(n):
        F.append(x)
        x=sq(x)
    assert x==2 and prime(n)
    return mul,F

def verify(limit=1021):
    expect=[(n,t) for n in range(7,limit+1) if prime(n) for t in range(3,n//2+1)]
    oldn=0
    count=0
    with open('witnesses.csv') as f:
        for row in csv.reader(f):
            n,p,t,x=map(int,row[:4])
            y=int(row[4],16)
            assert (n,t)==expect[count]
            if n!=oldn:
                mul,F=field(n,p)
                oldn=n;oldp=p
            assert p==oldp and 1<x<1<<n and 1<y<1<<n and (x^y)>1
            # The t-fold square of a polynomial word z is z(F[t]).
            def frob(z):
                u=1;v=0
                while z:
                    if z&1:v^=u
                    z>>=1
                    if z:u=mul(u,F[t])
                return v
            # Direct repeated squaring using bit spreading.
            mask=(1<<n)-1
            def square(v):
                w=int.from_bytes(b''.join(spread[i] for i in v.to_bytes((n+7)//8,'little')),'little')
                while w>mask:
                    h=w>>n;w &= mask
                    for j in js:w ^= h<<j
                return w
            js=[i for i in range(p.bit_length()) if p>>i&1]
            a=frob(x)
            b=y
            for _ in range(t):b=square(b)
            assert mul(a^x,mul(y,y)^y)==mul(b^y,mul(x,x)^x)
            count+=1
    assert count==len(expect)
    print(count,'run collisions verified in',len(set(n for n,t in expect)),'prime dimensions through',limit)

spread=[sum(((i>>k)&1)<<(2*k) for k in range(8)).to_bytes(2,'little') for i in range(256)]
if __name__=='__main__':verify(int(sys.argv[1]) if len(sys.argv)>1 else 1021)
