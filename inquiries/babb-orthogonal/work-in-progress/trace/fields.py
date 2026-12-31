from pathlib import Path
import csv

if not __debug__:
    raise SystemExit('Run with assertions enabled')

def divmod2(a,b):
    while a.bit_length()>=b.bit_length():
        a ^= b<<(a.bit_length()-b.bit_length())
    return a
def gcd(a,b):
    while b:a,b=b,divmod2(a,b)
    return a
def mul(x,y,f):
    c=0
    while x:
        if x&1:c ^= y
        x //=2
        y*=2
    return divmod2(c,f)
def power(x,n,f):
    c=1
    for digit in bin(n)[2:]:
        c=mul(c,c,f)
        if digit=='1':c=mul(c,x,f)
    return c
def irreducible(f):
    n=f.bit_length()-1
    x=2
    for i in range(1,n+1):
        x=mul(x,x,f)
        if i<=n//2 and gcd(f,x^2)!=1:return False
    return x==2
def derivative(x,d,f):
    return power(x,d,f)^power(x^1,d,f)


def inputs():
    with (Path(__file__).resolve().parent / 'cubic.csv').open() as file:
        rows=csv.reader(file)
        next(rows)
        for row in rows:
            n,f,d,ap=map(int,row[:4])
            assert irreducible(f)
            R=2**pow(3,-1,n)
            assert (d-1-R+R**2)%(2**n-1)==0
            if ap:
                assert n==5
                for h in range(1,2**n):
                    seen=set()
                    for x in range(2**n):
                        if (x^h)>x:
                            v=power(x,d,f)^power(x^h,d,f)
                            assert v not in seen
                            seen.add(v)
                    assert len(seen)==2**(n-1)
            else:
                i,j,v=map(int,row[4:])
                assert derivative(i,d,f)==derivative(j,d,f)==v
                assert len({i,i^1,j,j^1})==4
            yield n, f, d
    for n in [26,28]:
        f=next(t for t in range(2**n+1,2**(n+1),2) if irreducible(t))
        R=2**pow(3,-1,n)
        d=(R-R**2)%(2**n-1)+1
        yield n, f, d


if __name__ == "__main__":
    for values in inputs():
        print(*values)
