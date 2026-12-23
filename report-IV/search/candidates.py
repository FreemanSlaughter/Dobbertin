"""Select candidate units by arithmetic type, taking one class per orbit."""
from math import gcd
from itertools import combinations,product
from collections import Counter

def rot(d,n):
    return min((d<<j)%((1<<n)-1) for j in range(n))

def candidates(n):
    m=(1<<n)-1
    classes={}
    def put(d,group):
        if gcd(d,m)==1:
            key=min(rot(d,n),rot(pow(d,-1,m),n))
            classes.setdefault(key,set()).add(group)
    for j in range(1,n): put((1<<j)-1,'run')
    for i,j in combinations(range(1,n),2):
        put(1+(1<<i)+(1<<j),'weight3')
        for a,b in product([-1,1],repeat=2):
            put(1+a*(1<<i)+b*(1<<j),'signed3')
    # Ratio of two binomials, normalized by rotating each independently.
    for i,j in combinations(range(1,n//2+1),2):
        for a,b,c in product([-1,1],repeat=3):
            put(c*((1<<i)+a)*pow((1<<j)+b,-1,m),'ratio')
    for i,j,k in combinations(range(1,n),3):
        put(1+(1<<i)+(1<<j)+(1<<k),'weight4')
    for i in range(1,n//2+1):
        for a,b,c in product([-1,1],repeat=3):
            put(c*((1<<i)+a)*pow((1<<i)+b,-1,m),'ratio')
    for i,j in combinations(range(1,n),2):
        put(-(1+(1<<i)+(1<<j)),'signed3')
    return classes
if __name__=='__main__':
    import sys
    for n in map(int,sys.argv[1:]):
        c=candidates(n)
        print(n,len(c), Counter(x for s in c.values() for x in s), file=sys.stderr)
        for d in c:print(n,d)
