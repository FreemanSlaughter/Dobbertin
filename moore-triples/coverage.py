"""Exact Betti bound for each primitive approximation. Output the minimum odd bound table."""
from math import comb

def B(l,s):
    out = 0
    for m in range(l+1):
        e=2*(s+m)
        a=sum(comb(e+i-1,i) for i in range(m,-1,-2))
        out+=comb(l,m)*((a<<e)+(m%2))
    return out

# For each possible odd n<=1100 report the longest s covered.
last=[0]*1101
limits=[]
for l in range(1,126):
    cost=[]
    for s in range(3,280):
        z=(B(l,s)-1)**2
        cost.append(z.bit_length()) # smallest n with z < 2^n
        if z.bit_length()>1100:
            break
    if cost[0]>1100:
        break
    limits.append(cost)
assert len(limits)<125 and all(row[-1]>1100 for row in limits)
for n in range(7,1101,2):
    if any(n%p==0 for p in range(2,n) if p*p<=n):
        continue
    r=[sum(h<=n for h in row)+2 for row in limits if row[0]<=n]
    print(n,len(r),*r)
