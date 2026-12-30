#!/usr/bin/env python3
"""Verify the degree-1439 coefficient with exact matrices and no third-party code."""
from csv import reader
from functools import lru_cache
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

E, P = 75, 1439
SUPPORT = (0, 329, 464, 828)
SLOTS = (264, 223, 212, 0)
EDGES = SLOTS[1:]
D = tuple((SLOTS[0]-u) % E for u in EDGES)
CUTS = (0, 18, 37, 56, 75)
INDICES = list(product(range(3), repeat=4))
I = ((1,0,0), (0,1,0), (0,0,1))


def transpose(A):
    return tuple(zip(*A))


def mult(A, B):
    Bt = transpose(B)
    return tuple(tuple(a*d+b*e+c*f for d,e,f in Bt) for a,b,c in A)


def inverse_numerator(G):
    def cross(x, y):
        a,b,c = x
        d,e,f = y
        return (b*f-c*e, c*d-a*f, a*e-b*d)
    x,y,z = G
    H = (cross(y,z), cross(z,x), cross(x,y))
    M = mult(G, transpose(H))
    d = M[0][0]
    assert d and M == tuple(tuple(d*x for x in r) for r in I)
    return H, d*d


def plans():
    assert all(P % p for p in range(2, isqrt(P)+1))
    assert gcd(E, *SLOTS) == gcd(E, P) == 1
    x = {(E*u) % P for u in SUPPORT}
    assert any({(s-t) % P for s in x} == set(SLOTS) for t in x)
    assert len({u % E for u in SLOTS}) == 4
    assert D == (41, 52, 39) and 41*11 % E == 1
    path = [(-j*D[0]) % E for j in range(E)]
    assert set(path) == set(range(E))
    groups = [path[a:b] for a,b in zip(CUTS, CUTS[1:])]
    for g in groups:
        assert (g[-1]-D[0]) % E not in g
        assert all((i-j) % E not in D[1:] for i in g for j in g)
    return groups


def bases(groups):
    data = {}
    with Path(__file__).with_name("bases.csv").open(encoding="ascii", newline="") as fh:
        src = reader(fh)
        next(src)
        for row in src:
            slot, scale, *m = map(int, row)
            assert len(m) == 9 and slot not in data and scale == 4
            data[slot] = [m[3*j:3*j+3] for j in range(3)]
    assert tuple(data) == EDGES
    out, inc = {}, {}
    det2 = 1
    for j, slot in enumerate(EDGES):
        sites = [h[-1] for h in groups] if j == 0 else range(E)
        for i in sites:
            c = (i+slot) % E
            bound = 1 << (12*E+c)
            lo, hi = 4096, 8192
            while hi-lo > 1:
                mid = (lo+hi)//2
                if mid**E <= bound:
                    lo = mid
                else:
                    hi = mid
            assert lo**E <= bound < (lo+1)**E
            scale = (1 << 32, lo << 16, lo*lo)
            G = tuple(tuple(v*w for v,w in zip(r, scale)) for r in data[slot])
            H, d2 = inverse_numerator(G)
            det2 *= d2
            out[i, j] = G
            inc[(i-D[j]) % E, j] = H
    return inc, out, det2


@lru_cache(None)
def row_terms(wraps):
    # Directly generate every word of length one, two or three.
    result = {}
    for degree in (1, 2, 3):
        for word in product(range(4), repeat=degree):
            k = tuple(word.count(u) for u in range(4))
            result[k] = result.get(k, 0) + (1 << sum(wraps[u] for u in word))
    return result


def raw(i):
    coeff = row_terms(tuple((i+u)//E for u in SLOTS))
    table = {}
    for n,r,u,v in INDICES:
        values = []
        for h in range(3):
            for g in range(3):
                values.append(sum(
                    (3-h-n-r-k) * coeff.get((k,g,u,v), 0)
                    for k in range(3-h-n-r)))
        table[n,r,u,v] = values
    return table


def leg(tensor, j, base):
    # Index j is external to the path. Transform this index only.
    result = {}
    for idx in INDICES:
        if idx[j]:
            continue
        keys = [idx[:j]+(s,)+idx[j+1:] for s in range(3)]
        A,B,C = [tensor[k] for k in keys]
        for k,(x,y,z) in zip(keys, base):
            result[k] = [x*a+y*b+z*c for a,b,c in zip(A,B,C)]
    return result


def group_norm(group, inc, out):
    top = out[group[-1], 0]
    Q = mult(transpose(top), top)
    for i in reversed(group):
        T = raw(i)
        for j, A in enumerate((inc[i,1], inc[i,2], out[i,1], out[i,2])):
            T = leg(T, j, A)
        nxt = [[0]*3 for _ in range(3)]
        for v in T.values():
            H = [v[0:3],v[3:6],v[6:9]]
            contribution = mult(mult(H, Q), transpose(H))
            for j in range(3):
                for k in range(3):
                    nxt[j][k] += contribution[j][k]
        Q = nxt
    bottom = inc[group[0], 0]
    A = mult(mult(bottom, Q), transpose(bottom))
    norm = sum(A[i][i] for i in range(3))
    assert norm > 0
    return norm


if __name__ == "__main__":
    groups = plans()
    inc, out, det2 = bases(groups)
    lhs = prod(group_norm(g, inc, out) for g in groups)
    rhs = det2 << P
    assert lhs < rhs
    assert (rhs*10**6)//lhs == 1330154
    print("Group lengths", [len(g) for g in groups])
    print("Ratio in parts per million", (rhs*10**6)//lhs)
