#!/usr/bin/env python3
"""Independently check mixed-site endpoint certificates and exact Betti bounds."""
import csv
import gzip
from collections import Counter, defaultdict
from itertools import combinations
from math import comb, isqrt
from fractions import Fraction
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O so all assertions are active.")


def prime(x):
    return x>=2 and all(x%d for d in range(2,isqrt(x)+1))


PRIMES = [p for p in range(5,152) if prime(p)]
MOD = 8191
assert prime(MOD)


def times(a,b):
    ans = 0
    while b:
        if b&1:
            ans ^= a
        a <<= 1
        if a>=8192:
            a ^= 0x201b
        b >>= 1
    return ans


# The orbit has all 8191 nonzero polynomial residues. Each therefore has
# an inverse and the quotient ring is the claimed field.
POW = [1]
while True:
    a = times(2,POW[-1])
    if a==1:
        break
    assert a and len(POW)<MOD
    POW.append(a)
assert sorted(POW)==list(range(1,8192))
INV = {x:POW[-i] for i,x in enumerate(POW)}


def betti():
    # Direct rational expansion of every shifted term, one index at a time.
    terms = 0
    for p in PRIMES:
        series = [1]+[0]*(2*p)
        for step in [1]*(2*p)+[2]*(4*p):
            for j in range(1,len(series)):
                series[j] += step*series[j-1]
        base = 2**(2*p)*3**(4*p)
        bound = base*sum(series[::2])
        # Closed coefficients from the independent two-binomial convolution.
        for j,c in enumerate(series):
            assert c==sum(comb(2*p+i-1,i)*comb(4*p+j-i-1,j-i)*2**(j-i)
                          for i in range(j+1))
            terms += 1
        majorant = 8**(2*p)*4**(4*p)*Fraction(16,7)**(2*p)
        assert 0<bound<=majorant and majorant**2<2**(33*p)
        assert 16**4<2**5*7**4
    print(f'{terms:,} exact Betti coefficients at {len(PRIMES)} prime indices')


def reconstruct(row,p):
    state = int(row['seed'])
    assert 0<state<2**32
    z = []
    for _ in range(2*p):
        state = (1664525*state+1013904223)%2**32
        z.append(1+(state//256)%(MOD-1))
    changed = set()
    for item in row['replace'].split():
        k,e = map(int,item.split(':'))
        assert 0<=k<2*p and k not in changed and 0<e<MOD
        changed.add(k)
        z[k]=e
    return z


def rank(equations):
    # Work in the row span on the union of the sites mentioned.
    indices = sorted({j for eq in equations for j in eq})
    a = [[eq.count(j) for j in indices] for eq in equations]
    k = 0
    for col in range(len(indices)):
        column = [row[col] for row in a]
        if not any(column[k:]):
            continue
        # Use the current column, eliminating it from all rows below.
        j = next(j for j in range(k,len(a)) if column[j])
        if j!=k:
            a[k],a[j]=a[j],a[k]
            column = list(column)
            column[k],column[j]=column[j],column[k]
        for j in range(k+1,len(a)):
            if column[j]:
                a[j][:] = [(column[k]*x-column[j]*y)%MOD for x,y in zip(a[j],a[k])]
        k += 1
    return k


def graph(p,S):
    # Index i is x_i and p+i is y_i. Each row uses the three neighbors
    # with equal exponent (two at x and one at y).
    return [[(p if i<p else 0)+(i+s)%p for s in S] for i in range(2*p)]


def shortest(p,S,N,z,target):
    # Layer the graph starting from the extra critical row. Stop on the
    # first arrival at an active site, then evaluate all shortest paths
    # backwards using polynomial multiplication in the field.
    I = {(-s)%p:value for s,value in zip(S,(2,4,16))}
    assert len(I)==3 and set(I)!={*S}
    if target<p:
        assert target not in I and set(S)-set(I)-{target}
    else:
        assert 0 in S and target-p not in {(a-b)%p for a in S for b in S}
    levels = [{target}]
    while not levels[-1].intersection(I):
        assert len(levels)<=2*p
        step = {j for i in levels[-1] for j in N[i]}
        if target<p and target in step:
            assert step.intersection(I)
        levels.append(step)
    dist = len(levels)-1
    assert dist%2==(target>=p)
    H = {i:I[i] for i in levels[-1] if i in I}
    for layer in reversed(levels[:-1]):
        previous = {}
        for i in layer:
            next_sites = [j for j in N[i] if j in H]
            if not next_sites:
                continue
            assert i!=p
            e = 2 if i<p else 1
            s = sum(z[j] for j in N[i])
            a = 0
            for j in next_sites:
                b = times(H[j],H[j]) if e==2 else H[j]
                a ^= times(b,1^POW[(z[i]+e*(s-z[j]))%MOD])
            if i==target:
                assert layer==levels[0] and s%MOD==0 and a
                return dist
            denominator = 1^POW[(e*s)%MOD]
            assert denominator
            previous[i] = times(a,INV[denominator])
        H = previous
    raise AssertionError("No path to the extra critical row")


def endpoint(p,S,N,z,kind,t,counts):
    q = p
    assert len(z)==2*p and all(0<x<MOD for x in z)
    # Monomial restrictions for y_0 in the actual rows.
    assert sum(z[i] for i in N[q])%MOD==0
    I = {(-s)%p for s in S}
    for i in I:
        assert q in N[i]
        assert (z[i]+2*sum(z[j] for j in N[i] if j!=q))%MOD==0
    critical = {i for i,nb in enumerate(N) if sum(z[j] for j in nb)%MOD==0}
    if kind in ('D','H','YY'):
        target = t+p if kind=='YY' else t
        assert critical=={q,target}
        d = shortest(p,S,N,z,target)
        counts[('distance',d)]+=1
    else:
        assert critical=={q}
        if I==set(S):
            # The auxiliary value w is T in the given polynomial basis.
            w = 2
            assert any(times(1^POW[(2*z[q]-z[i])%MOD],INV[w])
                       ^ 1 ^ POW[(z[q]-z[i])%MOD] for i in I)
            counts['symmetric']+=1
    counts['endpoints']+=1


def rowcheck(p,S,N,row,counts):
    q = p
    k,t = row['type'],int(row['t'])
    assert 0<=t<p
    other = t+p if k=='YY' else t
    assert other!=q
    z = reconstruct(row,p)
    shared = []
    base = []
    tasks = {q,other}
    tasks.update((-s)%p for s in S)
    tasks.update((0 if other>=p else p)+(t-s)%p for s in S)
    for i in tasks:
        e = 2 if i<p else 1
        slots = [i]+N[i]*e
        both = {q,other}.intersection(slots)
        if len(both)==2:
            shared.append(i)
        else:
            assert len(both)==1
            restricted = [j for j in slots if j not in both]
            base.append(restricted)
            assert sum(z[j] for j in restricted)%MOD==0
    if k in ('B','H','O'):
        if k=='B':
            assert set(shared)=={q,t}
            assert len(base)==4
            extra = [[j for j in N[i] if j not in (q,t)] for i in (q,t)]
            assert rank(base+extra)==6
        else:
            assert shared==([q] if k=='H' else [t])
            assert len(base)==6 and rank(base)==6
    else:
        assert k in ('D','YY') and not shared and len(base)==8
    endpoint(p,S,N,z,k,t,counts)
    if k in ('D','YY'):
        shifted = [z[(i+t)%p] for i in range(p)]
        tail = [z[p+(i+t)%p] for i in range(p)]
        if k=='D':
            shifted,tail = [(2*b)%MOD for b in tail],shifted
        endpoint(p,S,N,shifted+tail,k,(-t)%p,counts)
    counts[k]+=1
    return k,t


def coverage():
    records = defaultdict(list)
    with gzip.open('bridges.csv.gz','rt',encoding='ascii') as source:
        for row in csv.DictReader(source):
            p,a,b,c = (int(row[key]) for key in ('p','a','b','c'))
            assert p in PRIMES and 0<=a<b<c<p
            records[p,(a,b,c)].append(row)
    counts = Counter()
    for p in PRIMES:
        # Every three-element set contains a nonzero member that can
        # be scaled to one. Generate all representatives independently.
        def canonical(S):
            return min(tuple(sorted((x*pow(y,-1,p))%p for x in S))
                       for y in S if y)
        wanted = {canonical((a,b,1)) for a,b in combinations([0]+list(range(2,p)),2)}
        actual = [S for n,S in records if n==p]
        assert len(actual)==len(wanted)
        assert {canonical(S) for S in actual}==wanted
        for S in actual:
            N = graph(p,S)
            data = [rowcheck(p,S,N,row,counts) for row in records[p,S]]
            kind,t = data[0]
            if kind=='D':
                assert t and len(data)==1
            elif kind=='B':
                if t:
                    assert data==[('B',t),('B',p-t)]
                else:
                    assert len(data)==2 and data[1][0]=='YY' and data[1][1]
            else:
                assert kind=='H' and t and data==[('H',t),('O',p-t)]
            counts['supports']+=1
    for k in ('D','B','H','O','YY'):
        print(f'{k} rows: {counts[k]:,}')
    print(f"{counts['supports']:,} scaling classes, {counts['endpoints']:,} endpoints")
    print(f"{counts['symmetric']:,} symmetric tests")
    print("Shortest-path lengths", sorted((k[1],v) for k,v in counts.items()
                                            if isinstance(k,tuple)))
    assert len(records)==39066
    assert tuple(counts[k] for k in ('D','B','H','O','YY'))==(36842,3388,30,30,1000)


if __name__=='__main__':
    coverage()
    betti()
