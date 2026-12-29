#!/usr/bin/env python3
"""Generate the four-residue tables using adjugate identities."""
import csv
from collections import Counter
from functools import cache
from heapq import heappop, heappush
from math import factorial, gcd

MAX_E = 128
COLUMNS = ['pairs','large_prime','smooth','candidates','C','B','G','P','L','F','Z']


@cache
def determinant_terms(E,g,t):
    # Adjugate coefficients of I+uX^R+vX^S for one exponent congruence.
    h = E//g
    terms = []
    previous = [1]
    for degree in range(1,E+1):
        current = []
        for i in range(degree+1):
            j = degree-i
            w = (previous[i-1] if i else 0)+(previous[i] if j else 0)
            coefficient = 0
            if j%g==0 and (i+t*(j//g))%h==0:
                assert (E*w)%degree==0
                coefficient = E*w//degree
                if coefficient:
                    terms.append((i,j,coefficient))
            current.append(coefficient-w)
        previous = current
    assert not any(previous)
    return terms


@cache
def support(E,R,S):
    g = gcd(E,R)
    t = S*pow(R//g,-1,E//g)%(E//g)
    return determinant_terms(E,g,t)


def norm(e,r,s):
    h = gcd(e,r,s)
    E = e//h
    terms = support(E,(r%e)//h,(s%e)//h)
    v = 1+sum(c << ((i*r+j*s)//e) for i,j,c in terms)
    return abs(v)**h


def translated(e,values,d):
    # Coefficients of X^d times the input in Q[X]/(X^e-2).
    q,k = divmod(d,e)
    return [x<<(q+1) for x in values[e-k:]]+[x<<q for x in values[:e-k]]


def column(e,exponents):
    # Compute the whole adjugate numerically in the e-term power basis.
    unit = [1]+[0]*(e-1)
    A = unit
    W = unit.copy()
    det = 1
    for degree in range(1,e+1):
        v = [sum(row) for row in zip(*(translated(e,A,d) for d in exponents))]
        assert (e*v[0])%degree==0
        coefficient = e*v[0]//degree
        A = [-x for x in v]
        A[0] += coefficient
        W = [x+y for x,y in zip(W,A)]
        det += coefficient
    assert not any(A) and det%2==1
    # The constant coefficient and rotated, doubled entries form the first column.
    w = [W[0]]+[2*x for x in reversed(W[1:])]
    common = gcd(det,*w)*(1 if det>0 else -1)
    m,w = det//common,[x//common for x in w]
    assert [sum(w[(i+j)%e] << ((i+j)//e) for j in (0,*exponents))
            for i in range(e)] == [m]+[0]*(e-1)
    return abs(det),m,w


def shift(e,w,k):
    return [w[(i+k)%e]<<((i+k)//e) for i in range(e)]


def exposure(e,gaps,d):
    if d%e==0 or gaps.count(d)>1:
        return False
    queue = [(0,0)]
    seen = set()
    while queue:
        value,i = heappop(queue)
        if i in seen:
            continue
        if i==d%e:
            return False
        seen.add(i)
        for j in gaps:
            if j<d and value+j<=d:
                heappush(queue,(value+j,(i+j)%e))
    return True


def strip(z,f):
    while (factor:=gcd(z,f))>1:
        z //= factor
    return z


def options(e,r,s):
    values = {a for a in range(1,e) if e%a==0}
    for t in range(3):
        if t*e>=s-r:
            break
        g = gcd(r,s-t*e)
        values.update(i for i in range(1,min(2*e,g+1)) if g%i==0 and gcd(e,i)==1)
    return sorted(a for a in values if (a+r)%e and (a+s)%e and gcd(a,e,r,s)==1)


def classify(e,r,s,N,choices):
    D = None
    for a in choices:
        if a==1 and strip(N,3)>1:
            yield a,'C'
            continue
        if D is None:
            det,D,w = column(e,(r,s))
            assert det==N
            x = shift(e,w,1)
            # Compute the largest eigenvector modulus.
            H = D
            for i in range(e):
                H = gcd(H,*(x[i]*w[j]-w[i]*x[j] for j in range(i)))
                if H==1:
                    break
        v = [x-y for x,y in zip(shift(e,w,a),w)]
        if any(z%H for z in v):
            yield a,'B'
        elif any(z%D for z in v) and 2*sum(gcd(D,z) for z in v if z%D)<D:
            yield a,'G'
        elif a==r==s-r:
            yield a,'P'
        elif e%a==0 and a>=3 and s==2*r:
            yield a,'L'
        elif (e%a==0 and len({0,r%a,s%a})==3
              and exposure(e,(r,s,r+a,s+a),s)):
            yield a,'F'
        else:
            yield a,'Z'


def short_pairs(e):
    for delta in range(1,5*e):
        if delta%e==0:
            continue
        maximum = e*((22*e-1)//min(e,delta)).bit_length()
        for r in range(1,maximum-delta):
            s = r+delta
            if r%e==0 or s%e==0:
                continue
            yield r,s,None


def ratio_pairs(e):
    groups = {}
    for a in range(1,2*e):
        if gcd(a,e)>1:
            continue
        for k in (1,2,3):
            for t in range(3):
                for s in range((k+1)*a+t*e,5*e,a):
                    r = k*a
                    if len({0,a%e,(a+r)%e,(a+s)%e})==4:
                        groups.setdefault((r,s),set()).add(a)
    for (r,s),values in groups.items():
        yield r,s,sorted(values)


def sieve(e):
    U = factorial(2*e)
    C = Counter()
    paths = []
    pairs = short_pairs(e) if e<=24 else ratio_pairs(e)
    for r,s,choices in pairs:
        C['pairs'] += 1
        N = norm(e,r,s)
        if strip(N,U)>1:
            C['large_prime'] += 1
            continue
        C['smooth'] += 1
        if choices is None:
            choices = options(e,r,s)
        C['candidates'] += len(choices)
        for a,code in classify(e,r,s,N,choices):
            C[code] += 1
            if code=='Z':
                paths.append((a,a+r,a+s))
    support.cache_clear()
    determinant_terms.cache_clear()
    return C,sorted(paths)


def arc(e,sites):
    for k in range(1,e):
        if gcd(k,e)>1:
            continue
        L = sorted((k*i)%e for i in sites)
        gaps = sorted(y-x for x,y in zip(L,L[1:]+[e]))
        if gaps[-2]<gaps[-1] and 2*gaps[-1]<e:
            return k
    return 0


def flip_path(e,sites):
    rows = [sum(1<<((i+j)%e) for j in sites) for i in range(e)]
    incident = [[R for R in rows if R>>j&1] for j in range(e)]
    full = (1<<e)-1

    def mixed(x,subset):
        return all(0 < x&R < R for R in subset)

    def assignments(x,fixed):
        if not mixed(x,[R for R in rows[1:] if R & fixed == R]):
            return
        if fixed == full:
            yield x
            return
        j = max((i for i in range(e) if not fixed>>i&1),
                key=lambda i:sum((R&fixed).bit_count()**3 for R in incident[i]))
        for bit in (0,1):
            yield from assignments(x|(bit<<j),fixed|(1<<j))

    def path(start):
        goal = (start>>1)|((start&1)<<(e-1))
        paths = {start:[]}
        queue = [(0,0,start)]
        while queue and len(paths)<10000:
            _,d,x = heappop(queue)
            if x == goal:
                return paths[x]
            for i in range(e):
                v = x^(1<<i)
                if v not in paths and mixed(v,incident[i]):
                    paths[v] = paths[x]+[i]
                    heappush(queue,((v^goal).bit_count(),d+1,v))
        return None

    for x in assignments(0,rows[0]):
        for j in sites:
            y = x|(1<<j)
            if mixed(y,incident[j]):
                route = path(y)
                if route is not None:
                    return y,j," ".join(map(str,route))
    raise ArithmeticError((e,sites))


def torus_path(e,m,w):
    for q in range(e):
        z = shift(e,w,q)
        for j in [0,1]:
            diff = [x+j*y for x,y in zip(w,z)]
            v = [sum(diff)%m]
            for t in diff[:-1]:
                v.append((v[-1]+t)%m)
            if all(x and (x+y)%m for x,y in zip(v,w)):
                return q,j
    raise ArithmeticError('No legal torus path',e,m)


def record(e,a,b,c):
    _,m,w = column(e,(a,b,c))
    q,j = torus_path(e,m,w)
    sites = sorted({0,a%e,b%e,c%e})
    k = arc(e,sites)
    info = ('','','') if k else flip_path(e,sites)
    return [e,a,b,c,m,q,j,k,*info]


def generate_degree(e):
    C,cases = sieve(e)
    records = [record(e,*t) for t in cases]
    print(f'e={e}  {C["pairs"]:,} pairs  {len(records):,} paths',flush=True)
    return e,C,records


def main():
    from multiprocessing import Pool
    import os
    with Pool(int(os.environ.get('JOBS',min(6,os.cpu_count() or 1)))) as pool:
        data = sorted(pool.imap_unordered(generate_degree,range(MAX_E,7,-1)))
    with open('sieve.csv','w') as table,open('paths.csv','w') as cert:
        summary = csv.writer(table,lineterminator='\n')
        paths = csv.writer(cert,lineterminator='\n')
        summary.writerow(['e',*COLUMNS])
        paths.writerow(['e','a','b','c','m','q','j','k','y','bit','steps'])
        for e,C,records in data:
            summary.writerow([e,*(C[k] for k in COLUMNS)])
            paths.writerows(records)


if __name__=='__main__':
    main()
