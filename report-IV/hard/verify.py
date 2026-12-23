"""Independently verify maximizing exponents and explicit derivative collisions."""
import csv, sys
from math import isqrt

sizes = [1279,2203,2281,3217,4423,5003,6079,8191]

def minimum(n,t):
    # The ell=1,k=0 value h is an upper bound. Enumerate through sqrt(h/21).
    h = 40+12*t
    def item(l):
        a,b = divmod(l*t,n)
        r = b if 2*b<n else b-n
        return l*(21*l+12*abs(r)+19),l,(l*t-r)//n,r
    return min(item(l) for l in range(1,isqrt(h//21)+1))

def check(n,p,t,x,y,l,k,r,h):
    assert all(n % d for d in range(2,isqrt(n)+1))
    assert minimum(n,t)==(h,l,k,r)
    scores=[minimum(n,j)[0] for j in range(3,n//2+1)]
    assert h==max(scores) and scores.index(h)+3==t
    assert 1<x<1<<n and 1<y<1<<n and (x^y)>1
    assert 0<p<1<<16 and p%2 and p.bit_count()%2==0
    # Spread bits by recursive shuffles, then reduce by T^n+p.
    steps=[]
    j=1<<(n-1).bit_length()
    mask=(1<<n)-1
    while j>1:
        j//=2
        steps.append((j, ((1<<(2<<(n-1).bit_length()))-1)//((1<<j)+1)))
    shifts=[i for i in range(16) if p>>i&1]
    def reduce(z):
        while z>mask:
            hi=z>>n
            z&=mask
            for i in shifts:z^=hi<<i
        return z
    def square(z):
        for j,m in steps:z=(z^(z<<j))&m
        return reduce(z)
    def power(z,count):
        for _ in range(count):z=square(z)
        return z
    def product(a,b):
        z=0
        while a:
            z^=b<<((a&-a).bit_length()-1)
            a&=a-1
        return reduce(z)
    # n prime, no F_2 roots and T^(2^n) = T modulo T^n+p.
    assert power(2,n)==2
    assert product(power(x,t)^x,square(y)^y)==product(square(x)^x,power(y,t)^y)
    print(n,t,h,l,k,r,'ties',scores.count(h),flush=True)

with open(sys.argv[1] if len(sys.argv)>1 else 'hard.csv') as f:
    rows=list(csv.DictReader(f))
assert sorted(int(z['n']) for z in rows)==sizes
for z in rows:
    check(*(int(v,16 if a=='y_hex' else 10) for a,v in z.items()))
