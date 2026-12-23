"""Verification of all ratios with two distinct weight-two Frobenius classes."""
from fields import irreducible, square
from math import gcd
from pathlib import Path
import csv

def cases(n):
    M=(1<<n)-1
    for i in range(1,n//2+1):
        for j in range(i+1,n//2+1):
            g,h=gcd((1<<i)+1,M),gcd((1<<j)+1,M)
            if min(g,h)>1 or max(g,h)>3: continue
            if gcd(i+j,n)>1 or gcd(j-i,n)>1: continue
            if n%2 and (i in (3*j%n,(-3*j)%n) or j in (3*i%n,(-3*i)%n)): continue
            yield i,j

def arithmetic(n,p):
    assert irreducible(p,n)
    lo=(1<<n)-1
    terms=[k for k in range(n) if (p>>k)&1]
    def reduce(x):
        while x>lo:
            y=x>>n
            x=x&lo
            for k in terms:x^=y<<k
        return x
    def mul(x,y):
        a=0
        while y:
            b=y&-y
            a ^= x<<(b.bit_length()-1)
            y -= b
        return reduce(a)
    cols=list(range(0,n,4))
    maps=[]
    # Build Frobenius tables on four-bit blocks independently.
    pows=[1<<k for k in range(n+3)]
    for i in range(n//2+1):
        blocks=[]
        for k in cols:
            b=[0]
            for t in pows[k:k+4]: b += [y^t for y in b]
            blocks.append(b)
        maps.append(blocks)
        pows=[reduce(square(x)) for x in pows]
    def power(x,i):
        z=0
        for k,t in zip(cols,maps[i]): z ^= t[(x>>k)&15]
        return mul(z,x)
    return power

def verify(filename,par):
    expected=[(n,i,j) for n in range(7,156) if n%2==par for i,j in cases(n)]
    got=[]
    last=0
    with Path(__file__).with_name(filename).open() as src:
        for row in csv.reader(src):
            n,i,j,p=map(int,row[:4])
            xs=[int(x,16) for x in row[4:]]
            if last!=n:
                f=arithmetic(n,p)
                last=n
                tail=p
            assert tail==p and len(xs)==len(set(xs))==4 and all(0<=x<1<<n for x in xs)
            for k in [i,j]:
                a,b,c,d=[f(x,k) for x in xs]
                assert a^b^c^d==0
            got.append((n,i,j))
    assert expected==got
    print(filename,len(got),'verified')

if __name__=='__main__':
    verify('pairs.csv',1)
    verify('even.csv',0)
