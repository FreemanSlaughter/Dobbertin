"""Verify the relative degree nine calculation with integer arithmetic.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'gold-cycles'))
from audit import exclusion, standard, upper_root


C = {3:41, 4:231, 5:1289, 6:7175, 7:39913, 8:221991}


def tests(n, b, h, orders, sharp):
    assert gcd(n,b)==1 and 0 < 2*b < n
    q = 1 << n
    y = upper_root(q, 2)
    count = min(3*h*h, h**3-1) if sharp else h**3-1
    for l in orders:
        for p in range(1,l):
            if gcd(l,p)!=1:
                continue
            delta = abs(l*b-p*n)
            if not 0 < (l-1)*delta < n:
                continue
            S = 1 << delta
            error = (h**3-1)*(4**l*S + 9**l)
            error += count*C[l]*(1+upper_root(q, 2*l))
            if q > 8 + y*error:
                return l,p
    return None


@lru_cache(None)
def bound(n,b,h):
    old = exclusion(n,b,h)
    if old:
        return old
    if h>9 and tests(n,b,h,[3],True):
        return 'sharp-3'
    result = tests(n,b,h,[6,7,8],False)
    if result:
        return 'cycle-'+str(result[0])
    return None


def check_words(m, b, l):
    """Use the residue of T in the two prime-degree fields as alpha."""
    assert m in (17,19) and 4<=l<=8
    h = (1<<m)-1
    tail = {17:9,19:39}[m]
    modulus = (1<<m) | tail

    def mul(a,b):
        c = 0
        while b:
            if b&1:
                c ^= a
            a <<= 1
            if a>h:
                a ^= modulus
            b >>= 1
        return c

    def power(a,k):
        c = 1
        while k:
            if k&1:
                c = mul(c,a)
            a = mul(a,a)
            k >>= 1
        return c

    # Prime m and a monic polynomial without linear factors.
    assert modulus&1 and bin(modulus).count('1')%2
    assert power(2,1<<m)==2
    assert all(h%z for z in range(2,1+isqrt(h)))
    B = 1<<b
    T = -pow(B,-1,h)
    assert all(gcd(sum(T**j for j in range(k)),h)==1
               for k in range(1,l+1))

    # Try all starting corners and all words of length through l-1.
    u = 2
    states = {0,1,u,u^1}
    for _ in range(l-1):
        v = power(u,B)
        ratio = mul(v,power(u,h-1))
        assert mul(ratio,u)==v
        assert u!=v and v>1
        after = set()
        for w in states:
            for i in (0,1):
                for z in (w^(u^v)*i, mul(ratio,w^i)^i):
                    z ^= 1^v
                    if z in (0,1,v,1^v):
                        assert w in (0,1,u,1^u)
                        bit = int(w>=2)
                        assert z == (w ^ (u*bit) ^ 1 ^ (v*(1-bit)))
                    after.add(z)
        u,states = v,after


def enumerate_shifts(n,b,stats):
    """Generate only shifts that could be standard in degree m."""
    m = n//9
    H = (1<<m)-1
    M = (1<<n)-1
    base = (1<<b)+1
    f = gcd(9,H)
    fields = [j for j in range(3,41) if j!=m and n%j==0]
    assert m<=40
    good = set()
    for s in standard(m):
        if (s-base)%f:
            continue
        a = ((s-base)//f*pow(9//f,-1,H//f)) % (H//f)
        good.update(range(a,H,H//f))
    good.discard(0)
    stats['degree-m'] += H-1-len(good)
    residual = []
    for a in sorted(good):
        d = base+a*(M//H)
        assert d%H in standard(m)
        h = H//gcd(a,H)
        if gcd(d,M)!=(1 if n%2 else 3):
            stats['gcd'] += 1
        elif bound(n,b,h):
            stats['index'] += 1
        else:
            for j in fields:
                if d%((1<<j)-1) not in standard(j):
                    stats[f'degree-{j:02}'] += 1
                    break
            else:
                residual.append(h)
                stats['returns'] += 1
    return residual


def main():
    counts,stats = Counter(), Counter()
    for m in range(2,42):
        n = 9*m
        H = (1<<m)-1
        for b in range(n//2+1):
            key = bound(n,b,H)
            if key:
                counts[key] += 1
                continue
            counts['restrictions'] += 1
            residual = enumerate_shifts(n,b,stats)
            if not residual:
                continue
            assert set(residual)=={H}
            l,p = tests(n,b,H,range(4,9),True)
            check_words(m,b,l)
            print('corner test m b count l p delta',m,b,len(residual),l,p,l*b-p*n)
    for k,v in sorted(counts.items()):
        print('pairs',k,v)
    for k,v in sorted(stats.items()):
        print('shifts',k,v)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    main()
