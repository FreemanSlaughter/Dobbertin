#!/usr/bin/env python3
"""Independent checks for the analytic Kasami lift exclusion."""
from collections import deque
from functools import cache
from itertools import product
from math import gcd
import csv
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required. Run without -O.")


def thresholds():
    table = list(csv.DictReader(Path('cutoffs.csv').open()))
    assert [int(row['index']) for row in table] == list(range(2,257))
    assert 2*7**8 < 8**8
    for row in table:
        p,m = int(row['index']),int(row['base_degree'])
        degree = (8+16+32)**p
        assert 2**m <= 3*degree**4 < 2**(m+1)
        assert 2**m>2*(p+1)*degree**2 and m<=24*p
    assert [int(r['base_degree']) for r in table[:10]]==[48,71,94,117,140,164,187,210,233,257]
    for d in range(2,10001):
        t = d-2
        planes = 3*d**4-4*d**3+5*d**2+2*(2*d+2)
        assert 3*d**4-planes==t*(4*t*t+19*t+24)>=0
        loss = d*(1+d-1+2)
        assert d**4+1-(d-1)*(d-2)*d*d-loss==3*t**3+15*t*t+22*t+9>0
    print(f'{len(table)} integer cutoffs, 9,999 plane and curve comparisons')


SHIFTS = [0,3,4,5]
POWERS = [2**i for i in SHIFTS]
ARROWS = [(SHIFTS[v]-SHIFTS[u],u,v) for u in (0,1) for v in (2,3)]


def expansion():
    # Expand the four products in F(x)+F(x+U) in the formal slots.
    terms = set()
    for with_one,with_U in product(range(2),repeat=2):
        choices = ['x']+['u']*with_U+['1']*with_one
        for slots in product(choices,repeat=4):
            terms.symmetric_difference_update((slots,))
    out = set()
    for slots in terms:
        X = [(j>=2)*POWERS[j]-(c=='x')*POWERS[j] for j,c in enumerate(slots)]
        U = tuple(j for j,c in enumerate(slots) if c=='u')
        out.add((tuple(X),U))
    return tuple(out)


TERMS = expansion()


@cache
def face(weights,arrow):
    # The four formal slots have distinct binary powers, even at a repeated site.
    expected = {((0,0,0,0),(0,)),((0,0,0,0),(1,))}
    if arrow:
        cost,u,v = arrow
        z = [0]*4
        z[u],z[v] = -POWERS[u],POWERS[v]
        expected.update([(tuple(z),(1-u,)),(tuple(z),(v,))])
    actual = set()
    for X,U in TERMS:
        w = sum(a*b for a,b in zip(weights,X))
        assert w>=0
        if w==0:
            actual.add((X,U))
    assert actual==expected


def arrows():
    count = parallel = 0
    face((1,1,1,1),None)
    for p in range(2,25):
        for A in range(p):
            orbit = [0]
            while (v:=(orbit[-1]+A)%p):
                orbit.append(v)
            q = len(orbit)
            assert q*gcd(p,A)==p and 2**(3*q)>=8
            for B,C in product(range(p),repeat=2):
                if not (A or B or C):
                    continue
                count += 1
                L = (0,A,B,C)
                active = min(z for z in ARROWS if L[z[1]]!=L[z[2]])
                d,u,v = active
                w = [3]*p
                w[L[u]],w[L[v]] = 2**(d+1),2
                for j in range(p):
                    W = tuple(w[(j+l)%p] for l in L)
                    face(W,active if j==0 else None)
                    for cost,i,h in ARROWS:
                        t = (W[h]<<cost)-W[i]
                        assert t>=0 and (t==0)==(j==0 and (cost,i,h)==active)
                if L[v] in orbit:
                    k = orbit.index(L[v])
                    twist = (SHIFTS[v]-3*k)%(3*q)
                    assert twist and gcd(twist,3*q)<3*q
                elif 2*L[v]%p in orbit:
                    parallel += 1
    print(f'{count:,} nontrivial lifts through index 24, {parallel:,} two-cycle constraints')


def palette_graphs():
    # In a normal basis Frobenius acts by rotation of the bits.
    def rotations(bits,shift):
        r = shift%bits
        return tuple(((x<<r)&((1<<bits)-1)) | (x>>(bits-r))
                     for x in range(1<<bits))

    def connected(colors,arrows):
        size,n = len(colors),len(arrows)
        valid = {s for s in product(colors,repeat=n)
                 if all(s[i]!=perm[s[j]] for i,(j,perm) in enumerate(arrows))}
        assert valid
        total = len(valid)
        queue = deque([valid.pop()])
        seen = set()
        while queue:
            s = queue.popleft()
            for j in range(n):
                key = (j,s[:j]+s[j+1:])
                if key in seen:
                    continue
                seen.add(key)
                for z in range(size):
                    t = s[:j]+(z,)+s[j+1:]
                    if t in valid:
                        valid.remove(t)
                        queue.append(t)
        assert not valid
        return total

    states = graphs = 0
    for p in range(2,6):
        for h in range(1,p):
            for exponent in (4,5):
                arrows = [((i+h)%p,rotations(3,exponent)) for i in range(p)]
                states += connected(range(8),arrows)
                graphs += 1
    for i,j in product(range(2),repeat=2):
        states += connected(range(4),[(1,rotations(2,i)),(0,rotations(2,j))])
        graphs += 1
    print(f'{graphs} palette graphs, {states:,} permitted colorings')


if __name__=='__main__':
    thresholds()
    arrows()
    palette_graphs()
