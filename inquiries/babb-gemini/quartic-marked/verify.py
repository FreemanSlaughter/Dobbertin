#!/usr/bin/env python3
"""Exact verification of the two full-cycle inequalities."""
from csv import reader
from functools import lru_cache
from itertools import product
from math import comb, factorial, gcd, isqrt, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions before verifying.")

ROOT = Path(__file__).resolve().parent
IDX = list(product(range(3), repeat=4))
CASES = [
    (1367, 104, (0,-15,-408,-526), (193,169,138,0)),
    (1291, 108, (0,13,264,420), (175,113,110,0)),
]


def eye(n, value=1):
    return [[value if i == j else 0 for j in range(n)] for i in range(n)]


def transpose(A):
    return list(zip(*A))


def mm(A,B):
    C = transpose(B)
    return [[sum(x*y for x,y in zip(v,w)) for w in C] for v in A]


def inverse_transpose(G):
    """Exact fraction-free diagonalization followed by direct multiplication."""
    n = len(G)
    assert all(len(r)==n for r in G)
    M = [list(a)+b for a,b in zip(G,eye(n))]
    prev = 1
    for i in range(n):
        pivot = M[i][i]
        assert pivot
        for j in range(n):
            if j == i:
                continue
            v = M[j][i]
            row = [pivot*x-v*y for x,y in zip(M[j],M[i])]
            assert all(x % prev == 0 for x in row)
            M[j] = [x//prev for x in row]
        prev = pivot
    R = [r[n:] for r in M]
    assert mm(R,G) == eye(n,prev)
    return transpose(R), prev**2


@lru_cache(None)
def coefficients(weights):
    h = weights[2]
    assert weights[3] == 1 and all(t%h==0 for t in weights[:3])
    # Numerator as an explicit polynomial in V and z. The reciprocal
    # denominator is (1-V)^(-3) (1-z)^(-1).
    numerator = [
        (0,1,1), (1,0,h), (1,1,h-3), (2,0,h*(h-3)),
        (1,2,1), (2,1,h+1), (3,0,1), (3,1,-1),
    ]
    values = {}
    for key in IDX:
        k, r = sum(key[:3]), key[3]
        value = sum(v*comb(k-u+2,2) for u,j,v in numerator if k>=u and r>=j)
        count = factorial(k)//prod(factorial(i) for i in key[:3])
        scale = prod((w//h)**j for w,j in zip(weights[:3],key[:3]))
        values[key] = value*count*scale
    return values


def tensor(e, slots, i, transforms):
    coeff = coefficients(tuple(1<<((i+u)//e) for u in slots))
    A = {}
    for n,r,u,v in IDX:
        row = []
        for l,g in product(range(3),repeat=2):
            k = 2-l-n-r
            row.append(coeff.get((k,g,u,v),0)-coeff.get((k-1,g,u,v),0))
        A[n,r,u,v] = row
    for j,G in enumerate(transforms):
        for key in IDX:
            if key[j]:
                continue
            keys = [key[:j]+(v,)+key[j+1:] for v in range(3)]
            a,b,c = (A[x] for x in keys)
            for x,(p,q,r) in zip(keys,G):
                A[x] = [p*aa+q*bb+r*cc for aa,bb,cc in zip(a,b,c)]
    return A


def gram(A, mark=None):
    """Return a 9 x 9 transfer, or a table retaining one pair of indices."""
    M = {(a,b):eye(9,0) for a,b in (product(range(3),repeat=2)
                                      if mark is not None else [(0,0)])}
    for key,x in A.items():
        a = key[mark] if mark is not None else 0
        for b in range(3 if mark is not None else 1):
            y = A[key[:mark]+(b,)+key[mark+1:]] if mark is not None else x
            H = M[a,b]
            for i,v in enumerate(x):
                if v:
                    l,g = divmod(i,3)
                    for j,w in enumerate(y):
                        H[l*3+j//3][g*3+j%3] += v*w
    return M if mark is not None else M[0,0]


def paired(H,J,G):
    weight = mm(transpose(G),G)
    result = eye(9,0)
    for (a,b),left in H.items():
        for (c,d),right in J.items():
            v = weight[3*a+c][3*b+d]
            block = mm(left,right)
            for i in range(9):
                for j in range(9):
                    result[i][j] += v*block[i][j]
    return result


def cycle_test(data, p, e, support, slots):
    assert all(p%d for d in range(2,isqrt(p)+1))
    assert gcd(p,e) == gcd(e,*slots) == 1 and 2 <= e < p
    assert any({(e*u+shift)%p for u in support} == set(slots) for shift in slots)
    assert all(s>t for s,t in zip(slots,slots[1:])) and slots[-1]==0
    d,a,b = [(slots[0]-u)%e for u in slots[1:]]
    assert len({0,d,a,b})==4
    count = gcd(d,e)
    assert (d,a,b,count) == ((24,55,89,8) if p==1367 else (62,65,67,2))
    assert (a%count)*(b%count)
    factor = 1
    outgoing, incoming = {}, {}
    for i in range(e):
        for j,t in enumerate(slots[2:]):
            G = data.pop((p,i,t))
            H, ds = inverse_transpose(G)
            factor *= ds
            outgoing[i,j] = G
            incoming[(i-(a,b)[j])%e,j] = H

    marks = {}
    used = set()
    if p == 1291:
        with (ROOT/"pair.csv").open(newline="",encoding="ascii") as fh:
            P = [list(map(int,line)) for line in reader(fh)]
        assert len(P)==9
        R,ds = inverse_transpose(P)
        for i in range(0,16,2):
            factor *= ds
            for j,slot,G in [(i,2,P),((i-a)%e,0,R)]:
                assert j not in used and (j-d)%e not in used
                used.update([j,(j-d)%e])
                marks[j] = (slot,G)

    def row(i):
        return tensor(e,slots,i,(incoming[i,0],incoming[i,1],
                                  outgoing[i,0],outgoing[i,1]))
    nodes = {}
    for i in range(e):
        if i in marks:
            slot,G = marks[i]
            nodes[i] = paired(gram(row(i),slot),gram(row((i-d)%e),slot),G)
        elif i not in used:
            nodes[i] = gram(row(i))
    norms = []
    for r in range(count):
        start = next(i for i in nodes if i%count == r)
        product_matrix = eye(9)
        i, steps = start, 0
        while True:
            product_matrix = mm(product_matrix,nodes.pop(i))
            jump = 2 if i in marks else 1
            steps += jump
            i = (i-jump*d)%e
            if i == start:
                break
        assert steps == e//count
        norm = sum(product_matrix[i][i] for i in range(9))
        assert norm > 0
        norms.append(norm)
    assert not nodes
    ratio = ((10**6 * factor)<<p)//prod(norms)
    print("p =",p,"cycles =",count,"ratio in parts per million =",ratio, flush=True)
    assert ratio>10**6
    return ratio


def verify():
    data = {}
    with (ROOT/"edges.csv").open(newline="",encoding="ascii") as fh:
        rows = reader(fh)
        assert next(rows) == ["p","row","slot"]+[f"b{i}{j}" for i in range(3) for j in range(3)]
        for line in rows:
            p,i,t,*a = map(int,line)
            assert len(a)==9 and (p,i,t) not in data
            data[p,i,t] = [a[:3],a[3:6],a[6:]]
    ratios = [cycle_test(data,*case) for case in CASES]
    assert not data
    assert ratios == [25378025, 1009951]


if __name__ == "__main__":
    verify()
