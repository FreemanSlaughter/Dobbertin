#!/usr/bin/env python3
"""Exact arithmetic and characteristic-two checks for geodesics.tex."""
from fractions import Fraction as Q
from math import comb, gcd, isqrt
from itertools import product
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


def slots(e, positions, mult):
    terms = [a+e*j for a,m in zip(positions,mult)
             for j in range(m.bit_length()) if m>>j & 1]
    assert len(terms) == 4 and len(set(terms)) == 4
    assert all(m%2 for m in mult)
    return sorted(terms)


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


def forbidden(e,a,b):
    D = {(i-j)%e for i,j in product([0,a,b],repeat=2)}
    return {(i+j)%e for i,j in product(D,repeat=2)}


def enumeration():
    pairs = [(x,y) for x,y in product(range(-2,3),repeat=2)
             if abs(x+y)<=2]
    assert len(pairs)==19
    for p,limit in ((2,8),(3,14),(5,16)):
        assert max(sum((i+t*j)%p!=0 for i,j in pairs)
                   for t in range(p)) == limit
    for e in range(25,150):
        for p in range(2,e+1):
            if e%p or any(p%i==0 for i in range(2,isqrt(p)+1)):
                continue
            assert e-e//p > (4 if p==2 else 8)+8
            if (e,p) not in ((25,5),(27,3)):
                assert e-e//p > {2:8,3:14,5:16}.get(p,18)+4
    assert Q(6*26,7)>22
    table = {
        6: ((8,13,14,19), {(23,26)}),
        12: ((7,8,19,20), {(17,20),(20,23),(23,26)}),
        16: ((7,8,19,20), {(11,12),(12,13),(13,14),(14,15),(15,26)}),
        22: ((8,13,14,19), {(5,6),(6,11),(11,16),(16,21),(21,26)}),
    }
    tested = 0
    proved = {}
    for e,p in ((25,5),(27,3)):
        for t in range(2,e-1):
            E = forbidden(e,1,t)
            assert E=={(i+j*t)%e for i,j in pairs}
            B = {x for x in range(e) if x%p and x not in E}
            if e==25:
                assert len(B)>=6
            if len(B)>4:
                continue
            assert len(B)>2 and e==27
            found = set()
            for r,s in product(range(2,e+1),repeat=2):
                for h,j in product(range(1,r),range(1,s)):
                    if r*s-(r-h)*(s-j)!=e or (h+t*j)%e:
                        continue
                    S = {(x,y) for x,y in product(range(r),range(s))
                         if x<h or y<j}
                    assert len(S)==e
                    if len({(x+t*y)%e for x,y in S})!=e:
                        continue
                    M = {(x+t*y)%e for x,y in S
                         if (x+1,y) not in S and (x,y+1) not in S}
                    assert len(M)==2 and B-M-{-x%e for x in M}
                    found.add(tuple(sorted(M)))
                    tested+=1
            proved[t] = tuple(sorted(B)),found
    assert proved==table
    return tested


def graph(e,a,b):
    d = distances(e,(0,a,b),0)
    assert all(cost%e==x for x,cost in enumerate(d))
    edges = [[(x+t)%e for t in (a,b) if d[x]+t==d[(x+t)%e]]
             for x in range(e)]
    def exit_counts(u):
        R = {(u-t)%e for t in (0,a,b)}
        todo = [u]
        H = {}
        while todo:
            x = todo.pop()
            for y in edges[x]:
                if y in R:
                    todo.append(y)
                else:
                    H[y] = H.get(y,0)+1
        return H
    L = set()
    for u in range(e):
        counts = exit_counts(u)
        if not counts:
            L.add(u)
        else:
            assert max(counts.values())==1
    assert 0 not in L and len(L)<=(4 if (a+b)%e==0 else 2)
    E = forbidden(e,a,b)
    U = set(range(e))-E-L-{-x%e for x in L}
    assert gcd(e,*U)==1
    return d,edges,U


def graph_tests():
    checked=0
    two_steps=0
    for e in range(25,35):
        for a in range(1,e):
            for b in range(a+1,2*e):
                if b%e in (0,a) or gcd(a,b,e)!=1:
                    continue
                d,edges,U = graph(e,a,b)
                count = [0]*e
                count[0] = 1
                for x in sorted(range(e),key=d.__getitem__):
                    for y in edges[x]:
                        count[y] += count[x]
                for w in U:
                    R = {(w-i)%e for i in (0,a,b)}
                    r = min(R,key=d.__getitem__)
                    assert r!=w and count[r]
                    two_steps += count[r]>1
                    checked += 1
    return checked,two_steps


def determinant(rows,columns):
    H = [[row.get(y,0) for y in columns] for row in rows]
    n = len(H)
    assert all(len(row)==n for row in H)
    value=1
    for i in range(n):
        j = next((t for t in range(i,n) if H[t][i]),None)
        if j is None:
            return 0
        H[j],H[i] = H[i],H[j]
        value = mul(value,H[i][i])
        for j in range(i+1,n):
            if H[j][i]:
                f = power[(log[H[j][i]]-log[H[i][i]])%period]
                for k in range(i,n):
                    H[j][k] ^= mul(H[i][k],f)
    return value


def geometry():
    total = ties = 0
    for e in (25,26,27,28,37,64,107):
        cases = {(1,2),(1,e-1),(1,e+2),(5,7),(e+2,2*e+3),
                 (1,3*e+2),(2*e+3,4*e+6),(3*e+2,4*e+5)}
        if e%2==0:
            cases.update({(1,e//2),(e//2,e+1),(1,e//2+1)})
        for a,b in sorted(cases):
            if gcd(a,b,e)>1:
                continue
            base=(0,a,b)
            d,edges,good = graph(e,a,b)
            for w in sorted({min(good),max(good),sorted(good)[len(good)//2]}):
                R = {(w-t)%e for t in base}
                r = min(R,key=d.__getitem__)
                active = {0,w}
                L = e*(max(d)//e+1)
                p = [L-c for c in d]
                q = [(x+p[x])//e for x in range(e)]
                assert all((x+p[x])%e==0 for x in range(e))
                for i in range(3):
                    mult = [1,1,1]
                    mult[i]=1+(1<<(i+1))
                    U = slots(e,base,mult)
                    J=[]
                    for u in active:
                        for t in base:
                            x=(u-t)%e
                            J.append({y:1 for y in edges[x]+[x] if y!=u})
                    assert rank(J)==6
                    for seed in range(1,32):
                        point=solve_torus(e,base,mult,active,{0},seed)
                        if point is None:
                            continue
                        Z,W=point
                        full,tight = jacobians(e,U,Z,W,p)
                        assert full==tight
                        if rank(full)<e:
                            continue
                        Z,W = solve_torus(e,base,mult,active,active,seed)
                        X = [frob(z,-q[x]) for x,z in enumerate(Z)]
                        full,tight = jacobians(e,U,Z,W,p)
                        assert full==tight
                        outside=sorted(set(range(e))-R)
                        columns=[y+e for y in outside if y]+[r+e]
                        minor=determinant([full[x] for x in outside],columns)
                        if not minor:
                            continue
                        diag=prod(full[x].get(x+e,0) for x in outside if x)
                        if not diag:
                            continue
                        # Rebuild the path sum from monomials independently
                        # of the direct derivative matrix.
                        F=[0]*e
                        F[r]=1
                        paths=[0]*e
                        paths[r]=1
                        for x in sorted(outside,key=d.__getitem__,reverse=True):
                            if d[x]>=d[r]:
                                continue
                            P=prod(frob(X[(x+t)%e],(d[x]+t-d[(x+t)%e])//e)
                                   for t in U if t)
                            assert bool(P^1)==bool(x)
                            for y in edges[x]:
                                term=power[(log[X[x]]+log[P]-log[X[y]])%period]
                                F[x]^=mul(term^1,F[y])
                                paths[x]+=paths[y]
                            if x and F[x]:
                                F[x]=power[(log[F[x]]-log[P^1])%period]
                        assert minor==mul(diag,F[0]) and paths[0]
                        ties+=paths[0]>1
                        total+=1
                        break
                    else:
                        raise AssertionError((e,a,b,w,i))
    return total,ties


if __name__=="__main__":
    print("Betti comparisons",betti())
    print("Exceptional cut shapes",enumeration())
    print("Usable directions and ties",graph_tests())
    print("Finite-field comparisons and ties",geometry())
