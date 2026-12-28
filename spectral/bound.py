from fractions import Fraction as Fr
from math import prod,isqrt,gcd
from functools import cache
def D(i):return (1<<i)*prod(2**k-1 for k in range(1,i+1))
@cache
def X(r,w): return sum(Fr(1+Fr(prod(2**w-2**k for k in range(1,i+1)),2**(w-1))*(2**(w-r)+2**r-3),D(i)) for i in range(2,min(6,w)))
gap=Fr(1,D(4))-Fr(1,D(5))-Fr(1,10000)
def choose(n,t):
    w=isqrt(4*n//3)
    best=(w*2,w,0)
    for j in range(1,w+1):
        x,y=sorted((j,t*j%n))
        a,b,c=sorted((x,y-x,n-y))
        if gcd(a,b)==1 and a+b<=w:
            best=min(best,(a+b,-a,a))
    assert best[0]<=w
    return (best[2],best[0])
if not __debug__:
    raise SystemExit("Enable assertions")
cases=0
worst=0
for n in range(83,256,2):
    if any(n%p==0 for p in range(3,isqrt(n)+1,2)):continue
    for t in range(2,n):
        r,w=choose(n,t)
        if w in (2,4):continue
        cases+=1
        value=(X(r,w)+X(1,4))**2/2**n
        assert value<gap**2,(n,t)
        if value>worst:
            worst=value
            record=(n,t,r,w)
print("Comparisons:",cases,"worst squared error at n,t,r,w =",record)
