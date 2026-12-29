#!/usr/bin/env python3
"""Exact arithmetic and characteristic-two checks for repeated.tex and denominator.tex."""
from fractions import Fraction as Q
from math import comb, gcd, isqrt
from itertools import combinations, product
from heapq import heappop, heappush

if not __debug__:
    raise RuntimeError("Run without -O")


def homogeneous(d, p, q):
    """Newton sums of the extended degree list, without a power series package."""
    H = [1]
    S = [0] + [2*p*2**i + 2*q*3**i for i in range(1, d+1)]
    for j in range(1, d+1):
        value, rem = divmod(sum(S[i] * H[j-i] for i in range(1, j+1)), j)
        assert not rem
        H.append(value)
    return H


def betti():
    z = Q(1, 6)
    assert 9 / z / (1-2*z)**2 == Q(243, 2) < 2**7
    assert 4 / (1-z)**2 == Q(144, 25) < 2**3
    count = 0
    for e in range(1, 25):
        for s in range(1, 3*e+1):
            H = homogeneous(e, s, e)
            d = 2 * (s + e)
            volume = 4**s * 9**e
            raw = sum(volume * sum((-1)**i * comb(d+j, i) * H[j-i]
                                   for i in range(j+1)) - (j > 0) * (-1)**j
                      for j in range(e+1))
            shifted = sum(comb(2*s+i-1, i) * comb(2*e+j-i-1, j-i) * 2**(j-i)
                          for j in range(e, -1, -2) for i in range(j+1))
            assert raw == e % 2 + volume * shifted
            assert raw - 1 < Q(243, 2)**e * Q(144, 25)**s
            count += 1
    return count


# Arithmetic in F_{2^17}. The full nonzero cycle checks the modulus itself.
period = (1 << 17) - 1
assert all(period % i for i in range(2, isqrt(period)+1))
power = []
log = [-1] * (period + 1)
x = 1
for j in range(period):
    assert x and log[x] == -1
    log[x] = j
    power.append(x)
    x <<= 1
    if x > period:
        x ^= (1 << 17) | 9
assert x == 1 and min(log[1:]) >= 0


def mul(x, y):
    return power[(log[x]+log[y]) % period] if x and y else 0


def prod(seq):
    x = 1
    for y in seq:
        x = mul(x, y)
    return x


def frob(x, n):
    return power[(log[x] << (n % 17)) % period] if x else 0


def rank(rows):
    pivots = {}
    for row in rows:
        row = row.copy()
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = row
                break
            old = pivots[i]
            factor = power[(log[row[i]] - log[old[i]]) % period]
            for j, value in old.items():
                entry = row.get(j, 0) ^ mul(factor, value)
                if entry:
                    row[j] = entry
                else:
                    row.pop(j, None)
    return len(pivots)


def constants():
    # Formal difference sets of two, three and four residues.
    for n, count in ((2,7),(3,37),(4,147)):
        units = [tuple(int(i == j) for j in range(n)) for i in range(n)]
        D = {tuple(a-b for a,b in zip(x,y)) for x,y in product(units, repeat=2)}
        E = {tuple(map(sum, zip(*t))) for t in product(D, repeat=3)}
        assert len(E) == count
    assert 7-4 >= 3 and 4+1 <= 7-1
    J, K = 73, 222
    assert J == 2*(37-1)+1 and K == 3*J+3
    assert 2*K**2+3 == 98571 and 98571 > 8**2
    total = 0
    for j in range(2,K+1):
        for h in range(1,j):
            if gcd(h,j) != 1:
                continue
            assert {(s*h)%j for s in range(j)} == set(range(j))
            for e in (98572,98573):
                assert e//2-1 >= (j-1)*h+2*j
                assert (e+1)//2+1+4*j < e
            total += 1
    # Improved parameters in denominator.tex.
    N, K, M = 2**36, 883, 29_000_000
    T0, T1 = 800_000, 4*M
    assert N > 1328**3 > K**3 and K == 3*(2*(147-1)+1)+4
    assert 2*K**3 + 2*K**2 + 2 < N//2
    assert 2*(K*(M+K**2)+2*M+2) < N
    assert M > K**2 and 8*M+4 < N and N//K > M
    for T in (T0, T1):
        J = 2*(6*T+149)+1
        assert J == 12*T+299 and 3*J == 36*T+897
        # Closing the cycle with an extra omitted block.
        assert max(2*J+r+1 for r in range(min(J,4))) <= 3*J
        assert 2*J+(J-1)+1 == 3*J
    assert T0-K > K**2 and 36*T0+897+7*K < M
    assert T1-K > M+K+K**2
    L = 36*T1+897+4*K
    assert L == 4_176_004_429 and 2*L+17*M < N//2
    assert 0 < N//2-K*M and Q(2*K*L,N//2-K*M) < 843
    assert 842*M+2*L < N//2
    return total


def primitive_triples():
    """Compare residue-wise minimal sums with the replacement argument."""
    count = 0
    for a,b,c in combinations(range(1,33),3):
        if gcd(a,b,c) > 1:
            continue
        # All represented residue classes must have cost below c*(a+b).
        cheapest = [c*(a+b)]*c
        for i,j in product(range(c),repeat=2):
            s = i*a+j*b
            cheapest[s%c] = min(s,cheapest[s%c])
        assert max(cheapest) < c*(a+b)
        p = next(i for i in range(1,c+1) if any((i*a-j*b)%c==0
                 for j in range(i*a//b+1)))
        q = next(i for i in range(1,c+1) if any((i*b-j*a)%c==0
                 for j in range(i*b//a+1)))
        if p*a != q*b:
            assert max(cheapest) <= (p-1)*a + (q-1)*b
        for x,y,z in ((a,b,c),(a,c,b),(b,c,a)):
            f = gcd(x,y)
            assert gcd(f,z) == 1
            assert {(s*z)%f for s in range(f)} == set(range(f))
            assert (f-1)*z + f*(y//f-1)*(x//f) >= max(cheapest)-c+1
        count += 1
    return count


def slots(e, positions, mult):
    terms = [a+e*j for a,m in zip(positions,mult)
             for j in range(m.bit_length()) if m>>j & 1]
    assert len(terms) == 4 and len(set(terms)) == 4
    assert all(m%2 for m in mult)
    return sorted(terms)


def check_vectors(e,U,base):
    # The three characters include every repeated occurrence except
    # the one lower occurrence removed from the chosen slot.
    def vector(x,offset):
        coords = [divmod(x+t-offset,e) for t in U if t != offset]
        lo = min(i for i,j in coords)
        row = {}
        for i,j in coords:
            row[j] = row.get(j,0)+(1<<(i-lo))
        return row

    basis = {}
    def reduce_row(row):
        while row and min(row) in basis:
            z = min(row)
            p = basis[z]
            a,b = p[z],row[z]
            row = {i:a*row.get(i,0)-b*p.get(i,0) for i in row.keys()|p.keys()
                   if a*row.get(i,0) != b*p.get(i,0)}
        return row

    used = set()
    for a in base:
        row = vector(0,a)
        used.update(row)
        row = reduce_row(row)
        assert row
        basis[min(row)] = row
    for a in base:
        t = next(t for t in U if t != a)
        for z in used:
            x = (z+a-t)%e
            if x:
                row = vector(x,a)
                if row.keys() <= used:
                    assert reduce_row(row), (e,base,U,x,a)


def character_tests():
    count = 0
    for e in (66,67,82):
        for a,b in combinations(range(1,e),2):
            if gcd(e,a,b) != 1:
                continue
            base = (0,a,b+e)
            for i,m in enumerate((3,5,9)):
                mult = [1,1,1]
                mult[i] = m
                check_vectors(e,slots(e,base,mult),base)
                count += 1
    return count


def solve_torus(e,base,mult,active,removed,seed):
    """Solves active product equations in the prime-order multiplicative group."""
    def fp(x,m):
        return power[(m*log[x])%period] if x else 0

    values = [pow(seed*31+x+2,5,period) for x in range(e)]
    W = [power[(131*x+seed**3)%period] if x in active-removed else 0
         for x in range(e)]
    basis = {}
    for w in sorted(active):
        z = power[values[w]]
        for a,m in zip(base,mult):
            if W[w]:
                num = 1^fp(W[w]^1,m)
                den = fp(z,m)^fp(z^W[w],m)
                if not num or not den:
                    return None
                rhs = (log[num]-log[den])%period
            else:
                rhs = (1-m)*values[w]%period
            row = {}
            for b,l in zip(base,mult):
                if b == a:
                    continue
                q,y = divmod(w+b-a,e)
                assert y not in active and y not in row
                row[y] = l*pow(2,q,period)%period
            while row and min(row) in basis:
                j = min(row)
                fact = row[j]
                other,r = basis[j]
                rhs = (rhs-fact*r)%period
                for y,t in other.items():
                    value = (row.get(y,0)-fact*t)%period
                    if value:
                        row[y] = value
                    else:
                        row.pop(y,None)
            assert row
            i = min(row)
            inv = pow(row[i],-1,period)
            basis[i] = {y:t*inv%period for y,t in row.items()}, rhs*inv%period
    for i in sorted(basis,reverse=True):
        row,rhs = basis[i]
        values[i] = (rhs-sum(t*values[y] for y,t in row.items() if y!=i))%period
    return [power[t] for t in values],W


def distances(e,base,v):
    dist = [max(base)*e]*e
    todo = [(0,v)]
    dist[v] = 0
    while todo:
        cost,x = heappop(todo)
        if cost != dist[x]:
            continue
        for t in base[1:]:
            y = (x+t)%e
            if cost+t < dist[y]:
                dist[y] = cost+t
                heappush(todo,(dist[y],y))
    return dist


def heights(e,base,still,v,d):
    R = {(w-a)%e for w in still for a in base}
    old = [0]*e
    columns = set(range(e))-R
    if v is not None:
        dist = distances(e,base,v)
        r = next(i for i in range(1,e) if (v+d*i)%e in R)
        terminal = (v+r*d)%e
        assert terminal not in still and dist[terminal] == r*d
        columns.remove(v)
        columns.add(terminal)
        extension = len(base) if len(base)==2 or d==base[1] and base[2]>e else 3*(base[2]//d)
        cap = (r+extension)*d
        old = [max(0,cap-x) for x in dist]
    p = [old[x] if x not in R else max(old)+5*max(base) for x in range(e)]
    for _ in range(len(base)):
        p = [old[x] if x not in R else min(t+p[(x+t)%e] for t in base[1:])
             for x in range(e)]
    if v is not None:
        assert p[terminal] == old[terminal]
    assert all(old[x] <= p[x] <= t+p[(x+t)%e] for x in range(e) for t in base)
    return p,R,columns


def jacobians(e,U,Z,W,p):
    # Directly evaluate the four ungrouped products, retaining every
    # derivative whose Frobenius exponent in the new variables is zero.
    s = [(x+p[x])//e for x in range(e)]
    rows,tight = [],[]
    for x in range(e):
        coords,terms = [],[]
        for u in U:
            q,y = divmod(x+u,e)
            r = q+s[y]-s[x]
            assert r>=0
            coords.append((y,p[x]==u+p[y]) if r==0 else None)
            z,w = frob(Z[y],q-s[x]),frob(W[y],q-s[x])
            terms.append((1,z,1^w,z^w))
        val = 0
        for j in range(4):
            val ^= prod(t[j] for t in terms)
        assert val == 0
        full,basic = {},{}
        for i,pair in enumerate(coords):
            if pair is None:
                continue
            y,keep = pair
            factors = [prod(terms[k][j] for k in range(4) if k!=i) for j in range(4)]
            for z,t in ((y,factors[1]^factors[3]),(y+e,factors[2]^factors[3])):
                if t:
                    full[z] = t
                    if keep:
                        basic[z] = t
        rows.append(full)
        tight.append(basic)
    return rows,tight


def test(e,base,mult,d,k,v=0):
    U = slots(e,base,mult)
    w = (v+k*d)%e
    assert w!=v
    active = {v,w}
    for i,removed in enumerate((set(),{v},active)):
        still = active if i==0 else {w}
        p,R,columns = heights(e,base,still,None if i==0 else v,d)
        for seed in range(1,33):
            point = solve_torus(e,base,mult,active,removed,seed)
            if point is None:
                continue
            Z,W = point
            full,tight = jacobians(e,U,Z,W,p)
            if i==2:
                def at(t):
                    q,y = divmod(t,e)
                    return frob(Z[y],q)
                if any(prod(at(x+b-a) for b in U if b!=a)==1
                       for x in range(e) if x not in active for a in base):
                    continue
                minor = [{y:x for y,x in row.items() if y-e in columns}
                         for j,row in enumerate(tight) if j not in R]
                if rank(minor)==len(minor):
                    break
            elif rank(full)==rank(tight)==e:
                break
        else:
            raise AssertionError((e,base,mult,d,k,v,i))


def geometry():
    counters = [0,0,0]
    for e in (7,8,13,23,61):
        for mult in ((1,7),(11,1),(3,3),(3,9),(5,17),(9,3)):
            for k in sorted({3,4,e-3,e-4}):
                test(e,(0,2*e-1),mult,2*e-1,k,e-2)
                counters[0] += 1
    for multiplier in (3,5,9):
        for kappa in range(3):
            mult = [1]*3
            mult[kappa] = multiplier
            for b in (2,19,61,62,121):
                test(122,(0,1,122+b),mult,1,37,117)
                counters[1] += 1
            for h,j in ((1,2),(1,7),(2,5),(3,5),(3,8),(7,8)):
                for d,k in ((1,128),(13,129)):
                    test(257,(0,h*d,j*d),mult,d,k,211)
                    counters[2] += 1
    return counters


if __name__ == "__main__":
    print("Betti coefficients", betti())
    print("Coprime step pairs", constants())
    print("Primitive triples", primitive_triples())
    print("Three-residue character tests", character_tests())
    print("Two-residue, unique-step and equal-cost intersections",geometry())
