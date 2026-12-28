"""Betti upper bounds for an affine determinant cover."""
from math import comb,isqrt
from functools import cache

def bits(l,s):
    # Complete intersection with l cubics and l+2s quadratics.
    # h(v) = [x^v] (1-2x)^(-l)(1-x)^(-l-2s)
    h=[1,3*l+2*s]
    for i in range(1,l):
        numer=(3*i+3*l+2*s)*h[i]-(2*(i-1)+4*l+4*s)*h[i-1]
        assert numer%(i+1)==0
        h.append(numer//(i+1))
    B=(l%2)+(3**l<< (l+2*s))*sum(h[l::-2])
    return ((B-1)**2).bit_length()

N=1500
limits=[]
for l in range(1,201):
    cost=[]
    for s in range(3,401):
        h=bits(l,s)
        cost.append(h)
        if h>N:
            break
    if cost[0]>N:
        break
    limits.append(cost)
assert len(limits)<200 and all(row[-1]>N for row in limits)
for n in range(7,N+1,2):
    if any(n%p==0 for p in range(2,isqrt(n)+1)):
        continue
    r=[sum(h<=n for h in row)+2 for row in limits if row[0]<=n]
    print(n,len(r),*r)
