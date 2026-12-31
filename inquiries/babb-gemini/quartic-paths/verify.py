#!/usr/bin/env python3
"""Exact arithmetic and characteristic-two checks for paths.tex and redundant.tex."""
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


def constants():
    units=[(0,0,0),(1,0,0),(0,1,0),(0,0,1)]
    E={tuple(i+j-k-l for i,j,k,l in zip(A,B,C,D))
       for A,B,C,D in product(units,repeat=4)}
    assert len(E)==55
    for v in product(range(2),repeat=3):
        assert sum(sum(i*j for i,j in zip(v,x))%2 for x in E)==24*int(any(v))
    assert [sum(x[2]==i for x in E) for i in range(-2,3)]==[6,12,19,12,6]
    for a in range(2,8):
        assert [sum(x[2]%a==i for x in E) for i in (0,1)]==(
            [31,24] if a==2 else [19,18] if a==3 else [19,12])
    for e,m in ((353,91),(354,77),(355,92)):
        lower=Q(e,4)-12 if e%2==0 else Q(e,3)-27
        assert m-1<lower<=m
        assert 2*m**3>(3*e-2*m)*(3*e-m)
    z=Q(77,356)
    assert z==Q(1,4)-Q(12,356)<=Q(1,3)-Q(27,356)
    assert 2*356*z**3>(3-2*z)*(3-z)
    assert 59+Q(353,10)<Q(353,2) and 19*(19-2)<353

    # Exact uniform-rank probabilities for the chain in Lemma 4.
    layer={(0,0,0):Q(1)}
    size=0
    for s in range(32):
        assert len(layer)==comb(s+2,2) and set(layer.values())=={Q(1,len(layer))}
        nxt={}
        for x,p in layer.items():
            for i,d in enumerate(units[1:]):
                z=tuple(a+b for a,b in zip(x,d))
                nxt[z]=nxt.get(z,0)+p*Q(x[i]+1,s+3)
            size+=1
        layer=nxt
    return size


def grid():
    # All minima are attained at the least possible L for each a.
    for a in range(2,8):
        L=(353+a-1)//a
        assert L>2*(31 if a==2 else 19)
        assert Q(L*(a-1),a+1)+1>2*(26 if a==2 else 14)+1
        assert Q(L*(a-1),a+1)+2>24+2
        if a==2:
            assert Q(L+8,3)>24+2
        else:
            assert Q(2*(L+2),a+1)>(18 if a==3 else 12)+1
    tests=0
    for a in range(2,25):
        for L in range(max((353+a-1)//a,4),211):
            for m in range(3,L):
                T=max(2*m,L+2-(a-1)*m)
                assert T>=Q(2*(L+2),a+1)
                assert T>=min(2*m,L)
                if a==2:
                    assert min(L,2*T-L)>=Q(L+8,3)
                if m*(a+1)<=L:
                    assert L-2*m+1 >= Q(L*(a-1),a+1)+1
                    if a>=8:
                        assert L>4*(m-1)
                tests+=1
    return tests


def examples():
    for e in (71,109,353,389):
        yield e,(0,5,7,11),"minimal"
        yield e,(0,5,15,35),"scaled"
        yield e,(0,5,15,35+e),"inactive"
        yield e,(0,5,5*(3+e),5*(7+2*e)),"inactive"
    for e in (90,180,360,450):
        yield e,(0,3,8,30),"mixed"
        yield e,(0,3,9,14),"horizontal-middle"
        yield e,(0,3,12,17),"horizontal-middle"
        yield e,(0,3,8,15),"horizontal-last"
        yield e,(0,5,7,21),"vertical-last"
        yield e,(0,5,8,48),"mixed"
        yield e,(0,2,9,14),"horizontal-last"
        yield e,(0,2,6,11),"horizontal-middle"
    for e in (385,495,605):
        yield e,(0,11,13,39),"vertical-last"
        yield e,(0,11,33,37),"horizontal-middle"
        yield e,(0,11,17,44),"horizontal-last"
        yield e,(0,11,145,e-11+3*145),"mixed"


def graph(e,U,kind):
    _,a,b,c=U
    D={(i-j)%e for i,j in product(U,repeat=2)}
    assert len(D)==13 and gcd(e,a,b,c)==1, (e,U,kind)
    E={(i+j)%e for i,j in product(D,repeat=2)}
    d=distances(e,U,0)
    assert all(h%e==x for x,h in enumerate(d))
    edges=[[ (x+t)%e for t in U[1:] if d[(x+t)%e]==d[x]+t] for x in range(e)]
    order=sorted(range(e),key=d.__getitem__)
    available=len(edges[0])==3
    records={}
    bad=set()
    if kind.startswith(('horizontal','vertical')):
        L=e//a
        V=c if kind=='horizontal-middle' else b
        assert a*L==e and gcd(a,V)==1
        for j,k in product(range(a),range(L)):
            assert d[(j*V+k*a)%e]==j*V+k*a
    for w in sorted(set(range(e))-E):
        if not edges[w]:
            continue
        R={(w-t)%e for t in U}
        first=min(R,key=d.__getitem__)
        if not available or kind=='minimal':
            r=first
        else:
            r=min((y for y in R if w in edges[y]),key=d.__getitem__)
        assert r!=w and r not in edges[0]
        path=[0]*e
        path[r]=1
        descendants=set()
        for x in reversed(order):
            if x!=r:
                path[x]=sum(path[y] for y in edges[x])
            assert not path[x] or x==r or x not in R
        assert path[0]>0
        triple=sum(path[y]>0 for y in edges[0])==3
        alias=False
        if triple and kind!='minimal':
            descendants.add(c%e)
            for x in order:
                if x==r or x not in descendants:
                    continue
                descendants.update(y for y in edges[x] if path[y])
                if any((x+t)%e in {a%e,b%e} for t in U[1:]):
                    alias=True
            if alias:
                assert kind.startswith(('horizontal','vertical')), (e,U,w)
                j=d[w]*pow(V,-1,a)%a
                k=(d[w]-j*V)//a
                if kind=='horizontal-middle':
                    m=b//a
                    assert m*(a+1)<=L and k>=L+1-m
                elif kind=='horizontal-last':
                    m=c//a
                    assert j==a-1 and k>=max(2*m,L+2-(a-1)*m)
                else:
                    assert L-1>=V>a and k==L-1
                bad.add(w)
                continue
        records[w]=r, path[0],triple,first!=r
    good={x for x in records if (-x)%e in records}
    assert gcd(e,*good)==1,(e,U,kind)
    return d,edges,records,len(bad)


def recurrence(e,U,d,edges,r,X,source=None):
    # Compute normalized path sums in the transformed field.  Restrict
    # to the intersection of the forward and backward reachable sets.
    order=sorted(range(e),key=d.__getitem__)
    to={r}
    for x in reversed(order):
        if any(y in to for y in edges[x]):
            to.add(x)
    begin=source or 0
    seen={begin}
    for x in order:
        if x in seen and x!=r:
            seen.update(y for y in edges[x] if y in to)
    assert r in seen
    F=[0]*e
    F[r]=1
    for x in reversed(order):
        if x==r or x not in seen:
            continue
        P=prod(frob(X[(x+t)%e],(d[x]+t-d[(x+t)%e])//e) for t in U[1:])
        if bool(P^1)!=bool(x):
            return 0
        for y in edges[x]:
            term=power[(log[X[x]]+log[P]-log[X[y]])%period]
            F[x]^=mul(term^1,F[y])
        if x and F[x]:
            F[x]=power[(log[F[x]]-log[P^1])%period]
    return F[begin]


def finite(e,U,d,edges,w,record,kind):
    r,h,triple,changed=record
    R={(w-t)%e for t in U}
    active={0,w}
    mult=(1,1,1,1)
    L=e*(max(d)//e+1)
    p=[L-c for c in d]
    q=[(x+p[x])//e for x in range(e)]
    assert all((x+p[x])%e==0 for x in range(e))
    J=[]
    for u in active:
        for t in U:
            x=(u-t)%e
            J.append({y:1 for y in edges[x]+[x] if y!=u})
    assert rank(J)==8
    for seed in range(1,32):
        point=solve_torus(e,U,mult,active,{0},seed)
        if point is None:
            continue
        Z,W=point
        full,tight=jacobians(e,U,Z,W,p)
        assert full==tight
        if rank(full)<e:
            continue
        Z,W=solve_torus(e,U,mult,active,active,seed)
        X=[frob(z,-q[x]) for x,z in enumerate(Z)]
        full,tight=jacobians(e,U,Z,W,p)
        assert full==tight
        outside=sorted(set(range(e))-R)
        columns=[y+e for y in outside if y]+[r+e]
        minor=determinant([full[x] for x in outside],columns)
        if not minor:
            continue
        diag=prod(full[x].get(x+e,0) for x in outside if x)
        if not diag:
            continue
        start=recurrence(e,U,d,edges,r,X)
        assert minor==mul(diag,start)
        if triple and kind!='minimal':
            _,a,b,c=U
            X[a%e]=X[b%e]
            X[c%e]=power[-2*log[X[b%e]]%period]
            for u in active:
                for t in U:
                    x=(u-t)%e
                    assert prod(frob(X[(x+i)%e],(d[x]+i-d[(x+i)%e])//e)
                                for i in U if t!=i)==1
            if not recurrence(e,U,d,edges,r,X,c%e):
                continue
            return 1
        return 0
    raise AssertionError((e,U,w,kind))


def summaries():
    cases=routes=ties=triple=aliases=tests=poles=changes=0
    for e,U,kind in examples():
        d,edges,R,num=graph(e,U,kind)
        cases+=1
        routes+=len(R)
        ties+=sum(h>1 for r,h,t,z in R.values())
        triple+=sum(t for r,h,t,z in R.values())
        changes+=sum(z for r,h,t,z in R.values())
        aliases+=num
        selected={min(R),max(R,key=lambda y:R[y][1]),
                  max(R,key=lambda y:R[y][3])}
        for y in sorted(selected):
            poles+=finite(e,U,d,edges,y,R[y],kind)
            tests+=1
    return cases,routes,ties,triple,aliases,changes,tests,poles


if __name__=="__main__":
    print("Betti comparisons",betti(),flush=True)
    print("Chain probabilities",constants(),flush=True)
    print("Grid inequalities",grid(),flush=True)
    print("Supports, directions, ties, triple starts, returns, changed terminals,",
          "determinants, specializations")
    print(summaries())
