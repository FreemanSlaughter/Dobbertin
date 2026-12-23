"""Direct verification in polynomial coordinates. Requires Python 3.10+."""
from functools import cache
from itertools import combinations
from math import gcd
from pathlib import Path
from collections import Counter
import csv
import sys
from fields import irreducible, square


def check(cond,*args):
    if not cond:
        raise ValueError(args)


def rotate(d,n):
    return min((d << r) % ((1 << n)-1) for r in range(n))


@cache
def standard(n):
    """All standard APN exponents up to rotation, including inverses."""
    m = (1 << n)-1
    ds = set()
    for k in range(1,n):
        if gcd(n,k)==1:
            ds.update((2**k+1,4**k-2**k+1))
    if n%5 == 0:
        ds.add(sum(2**(r*(n//5)) for r in range(1,5))-1)
    check(n%2==1)
    t = n//2
    h = (3*t+1)//2 if t%2 else t//2
    ds.update((2**t+3,2**t+2**h-1,2**(n-1)-1))
    ds.update([pow(d,-1,m) for d in ds])
    return {rotate(d,n) for d in ds}


@cache
def field(n,p):
    check(irreducible(p,n),'modulus',n,p)
    q=1 << n
    mask=q-1
    terms=[i for i in range(p.bit_length()) if (p>>i)&1]
    def reduce_poly(z):
        while z>=q:
            hi=z>>n
            z &= mask
            for i in terms:
                z ^= hi << i
        return z
    def mul(a,b):
        y=0
        while b:
            j=(b&-b).bit_length()-1
            y ^= a << j
            b &= b-1
        return reduce_poly(y)
    # Independent binary tables for conjugates x^(2^i).
    P=[]
    basis=[1<<j for j in range(n)]
    for i in range(n):
        row=[]
        for j in range(0,n,8):
            a=[0]
            for c in basis[j:j+8]:
                a += [b^c for b in a]
            row.append(a)
        P.append(row)
        basis=[reduce_poly(square(z)) for z in basis]
    check(basis==[1<<j for j in range(n)],'field',n,p)
    def frob(x,i):
        value=0
        for table in P[i%n]:
            value ^= table[x&255]
            x >>= 8
        return value
    def derivative(x,d):
        a,b=1,1
        for i in range(d.bit_length()):
            if (d>>i)&1:
                z=frob(x,i)
                a,b=mul(a,z),mul(b,z^1)
        return a^b
    return derivative


def support(n,w):
    return {rotate(1+sum(1<<i for i in bits),n)
            for bits in combinations(range(1,n),w-1)}


def candidates(n,kind):
    if kind in (4,5):
        return support(n,kind)
    if kind=='signed':
        return {rotate(2**a+2**b-1,n) for a,b in combinations(range(1,n),2)}
    if kind=='product':
        return {rotate((2**a+1)*(2**b+1),n) for a,b in combinations(range(1,n),2)
                if b!=n-a}
    raise ValueError(kind)


def read_file(name):
    with Path(name).open() as src:
        for row in csv.reader(src):
            a=list(map(int,row))
            if name=='prod.csv':
                n,p,i,j,x,y=a
                m=n
                d=rotate((1+2**i)*(1+2**j),n)
                kind='product'
            elif name=='signed.csv':
                n,m,p,d,x,y=a
                kind='signed'
            else:
                if name=='c.csv':
                    n,kind,m,p,i,j,k,l,x,y=a
                else:
                    n,kind,p,i,j,k,l,x,y,_=a
                    m=n
                check(0<i<j<k<n and ((kind==4 and l==0) or (kind==5 and k<l<n)),a)
                d=1+2**i+2**j+2**k+(2**l if l else 0)
            yield n,kind,m,p,d,x,y


groups={
    'c.csv':[(35,5),(39,5),(45,4),(45,5)],
    'p37.csv':[(37,5)],
    'p41.csv':[(41,5)],
    'p47.csv':[(47,4)],
    'prod.csv':[(53,'product')],
    'signed.csv':[(n,'signed') for n in range(35,48,2)]
}


def verify(name):
    expected={}
    good={}
    counts=Counter()
    sub=Counter()
    for n,kind in groups[name]:
        ds=candidates(n,kind)
        good[n,kind]=ds&standard(n)
        expected[n,kind]=ds-standard(n)
    for n,kind,m,p,d,x,y in read_file(name):
        check(d in expected[n,kind], 'duplicate or unexpected',n,kind,d)
        expected[n,kind].remove(d)
        check(m>=2 and n%m==0,'subfield',n,m)
        check(0<=x<1<<m and 0<=y<1<<m and x^y>1,'pair',x,y,m)
        derivative=field(m,p)
        check(derivative(x,d)==derivative(y,d),'not a collision',m,p,d,x,y)
        counts[n,kind]+=1
        sub[n,kind]+=int(m<n)
    for n,kind in groups[name]:
        check(not expected[n,kind], 'missing',n,kind,len(expected[n,kind]))
        print(n,kind,counts[n,kind]+len(good[n,kind]),len(good[n,kind]),
              counts[n,kind],sub[n,kind],flush=True)
    return sum(counts.values())


if __name__=='__main__':
    print('n class total standard excluded subfield')
    print('total checked',sum(verify(name) for name in (sys.argv[1:] or groups)))
