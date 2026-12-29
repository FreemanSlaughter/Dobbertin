#!/usr/bin/env python3
"""Exact comparisons and auxiliary finite checks for weighted.tex."""
from fractions import Fraction as Q
from itertools import permutations, product
from math import comb, gcd
from functools import reduce

if not __debug__:
    raise SystemExit("Assertions must be enabled.")


def times(x, y):
    """Multiplication in Z[sqrt(2)]."""
    a, b = x
    c, d = y
    return (a*c + 2*b*d, a*d + b*c)


def power(x, e):
    z = (1,0)
    for _ in range(e):
        z = times(z,x)
    return z


def constants():
    lower_log = Q(69314,100000)
    assert lower_log < sum(Q(1,j*2**j) for j in range(1,21))
    assert 3**200 < 2**317
    a,b = Q(2,3), Q(1,3)
    series = sum((a**j-b**j)/j**2 for j in range(1,29)) + 3*a**29/29**2
    limit = Q(4115,1000)
    assert 2*Q(317,200) - 1 + 2*series/lower_log**2 < limit
    assert limit + 4*Q(317,200) == Q(10455,1000)
    assert limit + 8 == Q(12115,1000)
    assert 2*2**57 > 3*25**12
    assert 19*3 == 57
    sqrt_upper = Q(1415,1000)
    assert sqrt_upper**2 > 2
    H = [0,0]
    for j in range(7):
        H[j%2] += comb(j+2,2) * comb(8-j,2) * 2**(j//2)
    for u,v,m,sharp in [(1,4,30,83),(3,5,35,97)]:
        D = [1,0]
        for i in (u,v):
            D[i%2] += 2**(i//2)
        D0 = D[0] + D[1]*sqrt_upper
        assert D0**800 < 2**(100*m - 823)
        x,y = times(power(H,2),power(D,24))
        z = 8*2**sharp - x
        assert y > 0 and z > 0 and z*z > 2*y*y
    return 3


# GF(4) with x^2+x+1=0.
M = [[0,0,0,0],[0,1,2,3],[0,2,3,1],[0,3,1,2]]


def field_product(seq):
    v = 1
    for t in seq:
        v = M[v][t]
    return v


def rank4(rows):
    pivots = {}
    for row in rows:
        while any(row):
            i = next(i for i,x in enumerate(row) if x)
            if i not in pivots:
                inv = M[row[i]][row[i]]
                assert M[inv][row[i]] == 1
                pivots[i] = [M[inv][a] for a in row]
                break
            row = [u ^ M[row[i]][v] for u,v in zip(row,pivots[i])]
    return len(pivots)


def block(p,t,lam):
    # Scale the central matrix by nonzero row and column factors,
    # taking the cycle in the order of addition by a.
    D = [1 ^ M[t[(j+1)%p]][lam[j]] for j in range(p)]
    A = [1 ^ M[t[j]][lam[j]] for j in range(p)]
    determinant = field_product(D) ^ field_product(A)
    rows = [[0]*p for _ in range(p)]
    for j in range(p):
        rows[j][j] = D[j]
        rows[j][(j+1)%p] = A[j]
    nullity = p-rank4(rows)
    assert (determinant==0) == (nullity>0)
    if not nullity:
        return 0
    if 0 in D or 0 in A:
        assert min(D.count(0),A.count(0)) >= nullity
        if nullity == p:
            assert len(set(lam)) == len(set(t)) == 1 and 0 not in lam
        return 1
    assert nullity == 1
    # The determinant is affine in each individual coordinate.
    changed = []
    for i in range(p):
        oldD,oldA = D[i-1], A[i]
        D[i-1] ^= lam[i-1]
        A[i] ^= lam[i]
        derivative = field_product(D) ^ field_product(A)
        D[i-1], A[i] = oldD, oldA
        assert (derivative!=0) == (lam[i]!=lam[i-1])
        if derivative:
            changed.append(i)
    if len(set(lam)) > 1:
        assert len(changed) >= 2
        if t.count(0) <= 1:
            assert any(t[i] for i in changed)
        return 2
    return 3 if lam[0] else 4


def blocks():
    counts = [0]*5
    for p in (3,5):
        for t in product((0,2,3),repeat=p):
            for lam in product(range(4),repeat=p):
                counts[block(p,t,lam)] += 1
    assert min(counts)>0 and sum(counts)==12**3+12**5
    return counts


def rank2(rows):
    basis = {}
    for x in rows:
        while x:
            i = x.bit_length()
            if i not in basis:
                basis[i] = x
                break
            x ^= basis[i]
    return len(basis)


def ties():
    count = 0
    for p in range(3,66,2):
        for gap in range(p):
            # gap zero denotes the one-slot differential from unequal
            # future offsets. Otherwise take the two-slot differential.
            rows = [1<<i for i in range(p)]
            if gap:
                rows = [v ^ rows[(j+gap)%p] for j,v in enumerate(rows)]
            differences = [v ^ rows[0] for v in rows[1:]]
            check = rank2(differences)
            assert check == p-(gcd(gap,p) if gap else 1)
            assert check >= 2
            assert reduce(int.__or__,differences,0) == (1<<p)-1
            count += 1
    return count


def transfers():
    # Delete full-nullity blocks and check uniqueness of the receiving block.
    count = 0
    for n in range(1,7):
        for U in permutations(range(n)):
            for cut in range(1<<n):
                keep = [i for i in range(n) if not ((cut >> i)&1)]
                targets = []
                for i in keep:
                    j = U[i]
                    while j not in keep:
                        j = U[j]
                    targets.append(j)
                assert sorted(targets) == keep
                count += 1
    return count


def capacities():
    # For given zero counts, using all eligible sources is the hardest
    # case. Marking a block increases its capacity by at most one and
    # increases demand by one. Test all pairs of permutations on four sites.
    count = 0
    for p in (3,5):
        for U,V in product(permutations(range(4)),repeat=2):
            for zeros in product(range(p+1),repeat=4):
                spare = 0
                for z,u,v in zip(zeros,U,V):
                    if zeros[u] + zeros[v] >= p:
                        spare += z-1
                    elif z:
                        spare += max(1,z-1)
                assert spare >= 0
                count += 1
    return count


def nonsingular_integer(rows):
    # Fraction-free elimination for the monomial exponent matrix.
    n = len(rows)
    denominator = 1
    for j in range(n):
        pivot = next(i for i in range(j,n) if rows[i][j])
        rows[j], rows[pivot] = rows[pivot], rows[j]
        y = rows[j][j]
        for i in range(j+1,n):
            for k in range(j+1,n):
                num = rows[i][k]*y - rows[i][j]*rows[j][k]
                rows[i][k], r = divmod(num,denominator)
                assert not r
            rows[i][j] = 0
        denominator = y
    assert denominator != 0


def single():
    count = 0
    for p in range(3,16,2):
        for a in range(1,p):
            if gcd(a,p)>1:
                continue
            for b,k in product(range(p),(1,2,4)):
                rows = [[0]*p for _ in range(p)]
                for i,row in enumerate(rows):
                    row[i] = 1
                    row[(i+a)%p] += 1
                    row[(i+b)%p] += 1 << k
                nonsingular_integer(rows)
                count += 1
    return count


def cycles():
    count = 0
    for p,d,ell in product((3,5,7,9,11,13,17,19),range(1,5),range(1,8)):
        for m0 in range(ell+1,ell+12):
            if gcd(m0,ell)>1:
                continue
            delta = pow(ell,-1,m0)
            eta,r = divmod(ell*delta-1,m0)
            assert r==0
            i = j = total = 0
            seen = set()
            for _ in range(p*d*ell):
                assert (i,j) not in seen
                seen.add((i,j))
                wrap,i = divmod(i+m0,ell)
                j = (j-delta+wrap*eta)%(p*d)
                total += wrap
            assert (i,j,total) == (0,0,p*d*m0)
            count += 1
    return count


if __name__ == "__main__":
    print("Exact constants and table rows", constants())
    print("GF(4) blocks by type", blocks())
    print("Tie spaces", ties())
    print("Block transfers", transfers())
    print("Zero patterns with both permutations", capacities())
    print("Single-slot integer determinants", single())
    print("Transitive shift tests", cycles())
