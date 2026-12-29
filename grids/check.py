"""Exact checks for the two cyclic-grid specializations.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Run with python3 -B check.py. Redirect stdout to regenerate examples.csv.
"""
from math import gcd
from functools import reduce
import sys

assert __debug__


def check_scales(n, h, j, U, rotations):
    e, l = 2**(n*j+h), U+1
    assert gcd(n,h)==1 and U>=4 and (U&(U-1))==0
    weights = [[0]*n for _ in range(n)]
    for i in range(n):
        for a in range(n):
            row, wrap = (i+a*h)%n, (i+a*h)//n
            t = 2**(a*j+wrap)
            weights[i][row] = t*U**a*l**(n-1-a) if rotations else t
    for i in range(n):
        for a in range(1,n):
            t = 2**(a*j+(i+a*h)//n)
            other = weights[(i+a*h)%n]
            for k in range(n):
                x, y = t*other[k], weights[i][k]
                v = U*x-l*y if rotations else x-y
                if a==1:
                    gap = U**n*e-l**n if rotations else e-1
                    assert gap>0 and v==gap*(i==k)
                else:
                    assert v>=0
                    if rotations:
                        assert v>0
                    else:
                        assert (v>0)==any((i+b*h)%n==k for b in range(a))


def examples():
    for n in range(2,8):
        g = next(a for a in (2,3,5) if gcd(a,n)==1)
        p = 2**g-1
        j = (-pow(n,-1,g))%g
        e, U = 2**(n*j+1), 2**g
        q = (e-1)//(U-1)
        c = (-1,1,0) if n==2 else (-3,1,2)
        assert sum(c)==0 and (e-1)//gcd(e-1,q)==U-1
        yield "grid", n, j, U, q, c
        lam = pow(2,pow(n,-1,g),p)
        assert lam!=1 and pow(lam,n,p)==2
        c2 = int(n>2)
        c0 = (-lam-c2*lam**2)%p
        if c0%2==0:
            c0+=p
        c = (c0,1,c2)
        U = 2**(2*g) if g==2 else 2**g
        assert (c0+lam+c2*lam*lam)%p==0 and (U-1)%p==0
        yield "rotations", n, 0, U, 5, c


def multiply(x,y,f):
    z=0
    while y:
        if y&1:
            z^=x
        y>>=1
        x<<=1
        if x.bit_length()==f.bit_length():
            x^=f
    return z


def power(x,a,f):
    z=1
    while a:
        if a&1:
            z=multiply(z,x,f)
        a>>=1
        x=multiply(x,x,f)
    return z


def remainder(a,b):
    while a and a.bit_length()>=b.bit_length():
        a^=b<<(a.bit_length()-b.bit_length())
    return a


def binary_gcd(a,b):
    while b:
        a,b=b,remainder(a,b)
    return a


def irreducible(f):
    degree=f.bit_length()-1
    x=2
    for k in range(1,degree+1):
        x=multiply(x,x,f)
        if k<=degree//2:
            assert binary_gcd(x^2,f)==1
    assert x==2


def witness(N,a,f):
    seen={}
    for x in range(2,2**N,2):
        delta=power(x,a,f)^power(x^1,a,f)
        if delta in seen:
            y=seen[delta]
            xs=(x,x^1,y,y^1)
            if len({power(z,a-1,f) for z in xs})>1:
                assert len(set(xs))==4 and reduce(int.__xor__, (power(z,a,f) for z in xs))==0
                return x,y
        else:
            seen[delta]=x


def main():
    print("test,order,h,j,r,q,c0,c1,c2,n,modulus,exponent,x,y")
    moduli={7:0x83,11:0x805,13:0x201b,17:0x20009}
    for f in moduli.values():
        irreducible(f)
    lines=0
    for kind,n,j,r,q,c in examples():
        check_scales(n,1,j,r,kind=="rotations")
        found=0
        for N,f in moduli.items():
            m=2**N-1
            if gcd(N,n)>1 or gcd(q,m)>1:
                continue
            s=2**(j+pow(n,-1,N))
            a=(1+r*pow(q,-1,m)*sum(v*s**i for i,v in enumerate(c)))%m or m
            pair=witness(N,a,f)
            if pair:
                print(kind,n,1,j,r,q,*c,N,f,a,*pair,sep=",")
                found+=1
        assert found>=2
        lines+=found
    count=0
    for n in range(2,13):
        for h in range(1,n):
            if gcd(n,h)!=1:
                continue
            for j in range(4):
                for U in (4,8,16,32):
                    check_scales(n,h,j,U,False)
                    count+=1
                    if 2**(n*j+h)*U**n>(U+1)**n:
                        check_scales(n,h,j,U,True)
                        count+=1
    print(f"Checked {count} scale arrays. Found {lines} examples for 12 formulas.",file=sys.stderr)


if __name__=="__main__":
    main()
