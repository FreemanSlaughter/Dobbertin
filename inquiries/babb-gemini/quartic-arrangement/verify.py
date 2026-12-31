#!/usr/bin/env python3
"""Verify the three-form bound in degree 1409 with exact matrices and no third-party code."""
from csv import reader
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions must be enabled.")

E, P = 86, 1409
SUPPORT = (0, -50, -396, -459)
SLOTS = (240, 218, 167, 0)
EDGES = SLOTS[1:]
D = tuple((SLOTS[0]-u) % E for u in EDGES)
CUTS = (0, 6, 12, 18, 24, 30, 36, 43)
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
    assert {(s+240) % P for s in x} == set(SLOTS)
    assert len({u % E for u in SLOTS}) == 4
    assert D == (22, 73, 68) and pow(11, -1, 43) == 4
    assert (34*4) % 43 == 7
    groups = [[(r-j*22) % E for j in range(a,b)]
              for r in (0,1) for a,b in zip(CUTS,CUTS[1:])]
    assert sorted(i for g in groups for i in g) == list(range(E))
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
            slot, *m = map(int, row)
            assert len(m) == 9 and slot not in data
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



def polynomial(h):
    # Work first with V and z. Expand W/(1-W) minus the correction
    # (h-1+z)^3 V^3 / ((1-z-hV)(1-z)^3(1-V)^3) by binomial coefficients.
    result = {}
    for k,j in product(range(7),range(3)):
        value = comb(k+j,j)*h**k - (j+k == 0)
        for d,b in product(range(k-2),range(j+1)):
            x = comb(d+b,b)*h**d*comb(k-1-d,2)
            for a in range(j-b+1):
                value -= x*comb(3,a)*(h-1)**(3-a)*comb(j-b-a+2,2)
        result[k,j] = value
    # Check the defining identity after multiplying the denominator through.
    def times(A, B):
        C = {}
        for (k,j),v in A.items():
            for (r,s),w in B.items():
                if j+s <= 2 and k+r <= 6:
                    C[k+r,j+s] = C.get((k+r,j+s), 0) + v*w
        return C
    T = {(1,0):-1,(0,1):-1,(1,1):1}
    W = {(1,0):h,(0,1):1}
    lhs = result
    for _ in range(3):
        lhs = times(lhs,{**T, (0,0):1})
    WT, W2, T3 = times(W,T), times(W,W), times(times(T,T),T)
    for p in result:
        assert lhs[p] == (W.get(p,0) + 3*WT.get(p,0)
                          + W2.get(p,0) - T3.get(p,0))
    return result


@lru_cache(None)
def row_terms(weights):
    h = weights[2]
    assert weights[3] == 1 and all(w % h == 0 for w in weights[:3])
    poly = polynomial(h)
    terms = {}
    for x in INDICES:
        k = sum(x[:3])
        ways = factorial(k)//prod(factorial(u) for u in x[:3])
        scale = prod((w//h)**a for w,a in zip(weights[:3],x[:3]))
        terms[x] = ways*scale*poly[k,x[3]]
    return terms


def raw(i):
    coeff = row_terms(tuple(1 << ((i+u)//E) for u in SLOTS))
    table = {}
    for n,r,u,v in INDICES:
        values = []
        for h,g in product(range(3),repeat=2):
            k = 2-h-n-r
            values.append(coeff.get((k,g,u,v),0)-coeff.get((k-1,g,u,v),0))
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
    assert (rhs*10**6)//lhs == 6919234247
    print("Group lengths", [len(g) for g in groups])
    print("Ratio in parts per million", (rhs*10**6)//lhs)
