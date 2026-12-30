"""Test cross coefficients against direct elimination of truncated series.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import product
from math import gcd
from random import Random

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

# GF(16) with defining polynomial X^4+X+1.
def times(a,b):
    c = 0
    while b:
        if b & 1:
            c ^= a
        a = (a<<1) ^ (19 if a & 8 else 0)
        b >>= 1
    return c

mul = [[times(a,b) for b in range(16)] for a in range(16)]
inv = [0]+[mul[i].index(1) for i in range(1,16)]


def frob(a,d):
    while d > 1:
        d >>= 1
        a = mul[a][a]
    return a


def distances(n,steps):
    dist = [0]+[10**6]*(n-1)
    for _ in range(n):
        for i in range(n):
            for s in steps:
                v = (i+s)%n
                dist[v] = min(dist[v],dist[i]+s)
    assert max(dist)<10**6
    return dist


def weight(n,a,b,s,values):
    d = values[a]+s-values[b]
    assert d>=0 and d%n==0
    return 1<<(d//n)


def cross(n,u,v,steps,dist,t,z):
    # Enumerate paths in the original basis and sum (1).
    origin = list(range(n))
    def recurse(a,p):
        if a==v:
            return (1,1)
        total = count = 0
        for s in steps:
            b = (a+s)%n
            if dist[(v-a)%n] != s+dist[(v-b)%n]:
                continue
            pb = p*weight(n,a,b,s,origin)
            edge = 1 ^ mul[frob(z[a],p)][inv[frob(t[b],pb)]]
            val,paths = recurse(b,pb)
            total ^= mul[edge][val]
            count += paths
        if a!=u:
            total = mul[total][inv[1 ^ frob(mul[z[a]][inv[t[a]]],p)]]
        return total,count
    return recurse(u,1)


def direct(n,u,v,steps,dist,t,z,D):
    # In the shortest-distance basis solve all noncritical equations,
    # without using path formulas. Work modulo Z^(D+1) with y_v=Z.
    T = [frob(a,1<<(dist[i]//n)) for i,a in enumerate(t)]
    Z = [frob(a,1<<(dist[i]//n)) for i,a in enumerate(z)]
    def factors(i):
        yield i,1
        for s in steps:
            b = (i+s)%n
            d = weight(n,i,b,s,dist)
            if d<=D:
                yield b,d
    rows = [list(factors(i)) for i in range(n)]
    y = [[0]*(D+1) for _ in range(n)]
    y[v][1] = 1

    def expansion(i,first):
        a = [Z[i] if first else 1]+[0]*D
        for j,p in rows[i]:
            for r in range(D,0,-1):
                for k in range(1,r//p+1):
                    if y[j][k] and a[r-k*p]:
                        coeff = mul[y[j][k]][inv[T[j]]] if first else y[j][k]
                        a[r] ^= mul[frob(coeff,p)][a[r-k*p]]
        return a

    def row(i):
        a,b = expansion(i,True),expansion(i,False)
        return [x^w for x,w in zip(a,b)]

    order = sorted(set(range(n))-{u,v},key=dist.__getitem__,reverse=True)
    for r in range(1,D+1):
        for i in order:
            y[i][r] = mul[row(i)[r]][inv[1 ^ mul[Z[i]][inv[T[i]]]]]
    assert all(not any(row(i)[1:]) for i in order)
    coeff = row(u)
    assert not any(coeff[1:D])
    return coeff[D]


def check(n,rng):
    counts = [0]*6
    for entries in product(*[(0,j,j+n) for j in range(1,n+1)]):
        steps = [s for s in entries if s]
        if gcd(n,*steps)!=1:
            continue
        counts[0]+=1
        dist = distances(n,steps)
        for j in range(1,n):
            h = 1<<((dist[j]+dist[-j])//n)
            if h>8:
                continue
            counts[1]+=1
            t = [rng.randrange(1,16) for _ in range(n)]
            z = [rng.choice([b for b in range(1,16) if b!=a]) for a in t]
            z[0],z[j] = t[0],t[j]
            counts[2]+=int(1 in t or 1 in z)
            for u,v,D in [(0,j,1),(j,0,h)]:
                value,paths = cross(n,u,v,steps,dist,t,z)
                assert paths>=1
                expected = frob(value,1<<(dist[u]//n))
                assert direct(n,u,v,steps,dist,t,z,D)==expected
                counts[3]+=1
                counts[4]+=int(paths>1)
                counts[5]+=int(expected==0)
    print(n,*counts)


if __name__=="__main__":
    print("order connected pairs zero_sum_pairs directions tied_paths zero_coefficients")
    rng = Random(107)
    for n in range(3,7):
        check(n,rng)
