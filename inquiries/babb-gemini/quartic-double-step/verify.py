#!/usr/bin/env python3
"""Exact arithmetic and characteristic-two checks for double.tex."""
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



def solve_torus(e, base, active, seed):
    """Solve all product equations in the prime-order multiplicative group."""
    values = [pow(seed*31+x+2,5,period) for x in range(e)]
    W = [power[(131*x+seed**3)%period] if x in active else 0
         for x in range(e)]
    basis = {}
    for w in sorted(active):
        for a in base:
            row = {}
            for b in base:
                if b == a:
                    continue
                q,y = divmod(w+b-a,e)
                assert y not in active and y not in row
                row[y] = pow(2,q,period)
            while row and min(row) in basis:
                j = min(row)
                fact = row[j]
                for y,t in basis[j].items():
                    value = (row.get(y,0)-fact*t)%period
                    if value:
                        row[y] = value
                    else:
                        row.pop(y,None)
            assert row
            i = min(row)
            inv = pow(row[i],-1,period)
            basis[i] = {y:t*inv%period for y,t in row.items()}
    for i in sorted(basis,reverse=True):
        row = basis[i]
        values[i] = -sum(t*values[y] for y,t in row.items() if y!=i)%period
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



def restricted(s,t):
    return s==2 or t in (s+1,2*s)


def kept(e,s,t):
    assert 2<=s<t<e
    B=(0,1,s,t)
    D={(x-y)%e for x in B for y in B}
    E={(x+y)%e for x in D for y in D}
    assert len(E)<=55 and {0,1,2,e-1,e-2}<=E
    lo=e//3+1 if restricted(s,t) else 4
    return set(range(lo,e-lo+1))-E


def direction_check():
    units=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    formal={tuple(i+j-k-l for i,j,k,l in zip(A,B,C,D))
            for A,B,C,D in product(units,repeat=4)}
    assert len(formal)==55
    assert Q(340,3)-1>111==55*2+1 and Q(115,2)>57==55+2
    total=thin=count=0
    few=340
    for e in range(73,340):
        mask=(1<<e)-1
        for s in range(2,e-1):
            if e<=114 or s==2:
                ticks=range(s+1,e)
            else:
                ticks=[t for t in (s+1,2*s) if t<e]
            for t in ticks:
                # Set operations in the proof.
                K=kept(e,s,t)
                assert any(x+1 in K for x in K)
                # Independently form the sumset B+B as a bit vector and
                # remove its signed differences from the designated interval.
                b=3|(1<<s)|(1<<t)
                a=b|(b<<1)|(b<<s)|(b<<t)
                a=(a&mask)|(a>>e)
                y=(a<<e)|a
                d=(y|(y>>1)|(y>>s)|(y>>t))&mask
                y=(d<<e)|d
                exc=y|(y>>1)|(y>>s)|(y>>t)
                lim=((2*e+2)//3 if s==2 or t-s in {1,s} else e-3)
                test=((1<<lim)-(1<<(e-lim+1))) & ~exc
                assert test==sum(1<<x for x in K)
                assert test&(test>>1)
                total+=1
                thin+=restricted(s,t)
                count+=len(K)
                few=min(few,len(K))
    assert (total,thin,count,few)==(302475,134902,17919169,10)
    return total,thin,count,few


def path_sum(e,B,lifts,a,r,X):
    F=[0]*e
    F[r]=1
    for j in range(r-1,-1,-1):
        P=prod(frob(X[(j+d)%e],q+a*((j+d)//e))
               for d,q in zip(B[1:],lifts[1:]))
        if bool(P^1)!=bool(j):
            return 0
        for d,q in zip(B[1:],lifts[1:]):
            if q==0 and j+d<=r:
                term=power[(log[X[j]]+log[P]-log[X[j+d]])%period]
                F[j]^=mul(term^1,F[j+d])
        if j and F[j]:
            F[j]=power[(log[F[j]]-log[P^1])%period]
    return F[0]


def local(e,a,m,H,p,q,k):
    B=(0,1,m,H)
    lifts=(0,0,p,q)
    U=tuple(a*d+e*t for d,t in zip(B,lifts))
    v=(7*m+H+3*a)%e
    order=[(v+j*a)%e for j in range(e)]
    active={v,order[k]}
    dist=distances(e,U,v)
    assert [dist[y] for y in order]==[a*j for j in range(e)]
    L=(a+1)*e-v
    heights=[L-t for t in dist]
    roots=[(i+heights[i])//e for i in range(e)]
    for j,x in enumerate(order):
        assert (x+heights[x])%e==0
        for d,u,t in zip(B,U,lifts):
            f,y=divmod(x+u,e)
            assert f+roots[y]-roots[x]==t+a*((j+d)//e)
    selected=[]
    for z in (0,k):
        R={(z-t)%e for t in B}
        exit=z+1
        if exit in R:
            exit=z+2
            if exit in R or m==2 and p==0:
                exit=z+3
        assert exit not in R
        selected.append((R,(R-{z})|{exit}))
    R=selected[1][0]
    r=min(R)
    assert r not in B and r<k
    starts=1+(p==0 and m<=r)+(q==0 and H<=r)
    if starts==3:
        assert m<H<r==k-H
        if k+H>=e:
            T={1,m,H}
            for z in (0,k):
                for d in B:
                    if z or d:
                        assert not T & {(z-d+i)%e for i in B if i!=d}
    elif starts==2:
        assert p==0 and m<r<=k-m and r<e-m
    for seed in range(1,32):
        Z,W=solve_torus(e,U,active,seed)
        J,tight=jacobians(e,U,Z,W,heights)
        assert J==tight
        if rank(J)!=e:
            continue
        for rows,cols in selected:
            assert determinant([J[order[j]] for j in sorted(rows)],
                               [order[t] for t in sorted(cols)])
        W[v]=0
        J,tight=jacobians(e,U,Z,W,heights)
        assert J==tight
        outside=[order[j] for j in range(e) if j not in R]
        minor=determinant([J[x] for x in outside],
                          [x+e for x in outside if x!=v]+[order[r]+e])
        diag=prod(J[x].get(x+e,0) for x in outside if x!=v)
        if not diag:
            continue
        X=[frob(Z[x],-roots[x]) for x in order]
        assert minor==mul(diag,path_sum(e,B,lifts,a,r,X))
        if minor:
            assert rank(J)==e
            return starts,starts==2 and e-H in range(m,r),starts==3 and k+H>=e
    raise AssertionError((e,a,m,H,p,q,k))


def samples():
    for e,a in ((73,1),(77,3),(79,8),(98,5),(113,115),(128,3),(353,11)):
        assert gcd(e,a)==1
        choices=[(2,4,0,0),(2,3,0,1),(3,4,0,0),(3,6,0,0),
                 (4,9,0,0),(5,8,0,0),(16,25,0,0),
                 (e-1,e-2,1,3),(e-2,e-1,0,0),
                 (e-1,3,0,2),(7,2,0,3),(e-2,5,2,6),
                 (e//2,3,0,1),(3,e//2,0,0),
                 (e//3-2,e//3+3,0,0)]
        for m in (2,3,4,7):
            choices.extend((m,H,0,q) for H,q in
                           ((e-1,0),(e-1,2),(e-m,0),(e-m,1),
                            (e-11,0),(e-12,3),(e-m-1,0),(e-m-1,5)))
        for m,H,p,q in choices:
            B=(0,1,m,H)
            if any(e%t==0 and len({d%t for d in B})==2
                   for t in range(9,e)):
                continue
            K=kept(e,*sorted((m,H)))
            for k in sorted({min(K),max(K),min(K,key=lambda k:(abs(k*2-e),k))}):
                yield e,a,m,H,p,q,k


def geometry():
    counts=[0,0,0]
    returns=alias=0
    for args in samples():
        n,y,z=local(*args)
        counts[n-1]+=1
        returns+=y
        alias+=z
    assert (counts,returns,alias)==([220,652,115],392,14)
    return counts,returns,alias


if __name__=="__main__":
    print("Betti comparisons",betti(),flush=True)
    print("Direction tests, restricted, directions, minimum",direction_check(),flush=True)
    print("Jacobian tests by first moves, returns, wrap cases",geometry())
