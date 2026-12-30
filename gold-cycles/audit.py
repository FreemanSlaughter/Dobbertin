"""Verify all residual norm cases, with explicit collisions and two-half moments.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd
from pathlib import Path
import sys


def upper_root(q, d):
    x = 1
    while x**d < q:
        x *= 2
    lo = 0
    while lo+1 < x:
        mid = (lo+x)//2
        if mid**d < q:
            lo = mid
        else:
            x = mid
    assert (x-1)**d < q <= x**d
    return x


@lru_cache(None)
def exclusion(n, b, h):
    q = 1 << n
    D = 1 << b if gcd(b,n)==1 else 1
    if q >= (4*D*h*h*(h-1))**2:
        return 'line'
    assert 0 < 2*b < n and gcd(b,n)==1
    y = upper_root(q, 2)
    s = 1 << (n-2*b)
    if q > 8 + y*((h**3-1)*(16*s+5)
                 + 7*(2*h*h-h-1)*(1+upper_root(q,4))):
        return 'square'
    for r,p in ((3,1),(4,1),(5,1),(5,2)):
        delta = abs(n*p-r*b)
        if not (0 < delta and (r-1)*delta < n):
            continue
        s = 1 << delta
        A = {3:41,4:231,5:1289}[r]
        if q > 8 + y*(h**3-1)*(4**r*s + 9**r + A*(1+upper_root(q,2*r))):
            return f'cycle-{r}'
    return ''


@lru_cache(None)
def standard(n):
    M = (1 << n)-1
    S = set()
    for j in range(1,n):
        if gcd(j,n)==1:
            z = 1 << j
            S.update((1+z,1-z+z*z))
    if n%2:
        T = 1 << (n//2)
        S.update((T+3,T+(1 << (-pow(4,-1,n) % n))-1,M-1))
    if n%5==0:
        S.add(M//((1 << (n//5))-1)-2)
    if n%2:
        S |= {pow(z,-1,M) for z in S}
    return {(z << i)%M for z in S for i in range(n)}


def candidates():
    counts = Counter()
    cuts = Counter()
    residual = {}
    for k in range(10,26):
        for m in range(2,33):
            if (k-9)*m >= 33:
                continue
            n = k*m
            M = (1 << n)-1
            H = (1 << m)-1
            norm = M//H
            fields = [j for j in range(3,41) if n%j==0]
            for b in range(n//2+1):
                key = exclusion(n,b,H)
                if key:
                    counts[key] += 1
                    continue
                assert m <= 16
                counts['enumerate'] += 1
                for a in range(1,H):
                    d = (1 << b)+1 + a*norm
                    h = H//gcd(a,H)
                    if gcd(d,M) != (1 if n%2 else 3):
                        cuts['gcd'] += 1
                    elif exclusion(n,b,h):
                        cuts['index'] += 1
                    else:
                        for j in fields:
                            if d % ((1 << j)-1) not in standard(j):
                                cuts[j] += 1
                                break
                        else:
                            residual[n,b,a] = d
                            cuts['residual'] += 1
    return counts, cuts, residual


def direct(n,tail,rows):
    def rem(x,y):
        while x.bit_length()>=y.bit_length():
            x ^= y << (x.bit_length()-y.bit_length())
        return x
    f = (1 << n)+tail
    def mul(x,y):
        z=0
        while y:
            bit=y&-y
            z ^= x << (bit.bit_length()-1)
            y -= bit
        return rem(z,f)
    def power(x,d):
        z=1
        while d:
            if d&1:
                z=mul(z,x)
            x=mul(x,x)
            d>>=1
        return z
    t=2
    for i in range(1,n+1):
        t=mul(t,t)
        if i<n and n%i==0:
            x,y=t^2,f
            while y:
                x,y=y,rem(x,y)
            assert x==1
    assert t==2
    for d,x,y in rows:
        assert 0<=x<1<<n and 0<=y<1<<n and (x^y)>1
        assert power(x,d)^power(x^1,d)==power(y,d)^power(y^1,d)


def moments(n,d,k):
    q = 1 << (n//2)
    M,N = q-1,q+1
    assert n%2==0 and 0<k<M
    L = M-(d*k%M)
    X=Y=0
    u=k
    while u:
        v=k-u
        if u>v:
            a=d*u%M or M
            b=(d*v%M or M) if v else 0
            X ^= int((a|b)==M and (a&b)!=M)
            c=(L-d*(u-v))*pow(2,-1,N)%N
            Y ^= int(c&L==c)
        u=(u-1)&k
    return X,Y


def main():
    counts,cuts,remain=candidates()
    if sys.argv[1:]==['--requests']:
        byrow=defaultdict(list)
        for n,b,a in remain:
            if n%2:
                byrow[n,b].append(a)
        for (n,b),row in sorted(byrow.items()):
            print(n,b,len(row),*sorted(row))
        return
    assert not sys.argv[1:]
    for key,value in sorted(counts.items()):
        print('triples',key,value)
    for key,value in cuts.items():
        print('exponents',key,value)
    tests={(110,31,307):4194323, (110,39,1625):1073872901,
           (130,37,4505):67108883, (130,41,1638):67108883}
    for key,k in tests.items():
        assert moments(key[0],remain.pop(key),k)==(0,1)
        print('moment',*key,k,0,1)
    groups=defaultdict(list)
    for line in Path('witnesses.txt').read_text().splitlines():
        n,b,a,x,y=map(int,line.split())
        groups[n].append((remain.pop((n,b,a)),x,y))
    assert not remain and set(groups)=={55,77}
    for n,tail in [(55,71),(77,101)]:
        direct(n,tail,groups[n])
        print('checked collisions',n,len(groups[n]))


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    main()
