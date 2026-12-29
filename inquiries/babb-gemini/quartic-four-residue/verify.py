#!/usr/bin/env python3
"""Independent standard-library verification of the four-residue sieve and paths."""
import csv
from collections import Counter
from functools import cache
from math import comb, gcd, prod
from pathlib import Path

if not __debug__:
    raise SystemExit('Do not use -O. Assertions are required.')


@cache
def representatives(d):
    # The units preserve all linear congruences of these coefficients.
    units = [k for k in range(1,d) if gcd(k,d)==1]
    rep = {}
    for a in range(d):
        for b in range(d):
            if (a,b) not in rep and gcd(a,b,d)==1:
                rep.update({(a*k%d,b*k%d):(a,b) for k in units})
    return rep


@cache
def newton(d,a,b):
    # Formal logarithmic derivative of det(1+uX^a+vX^b).
    traces = []
    result = []
    D = {(0,0):1}
    for k in range(1,d+1):
        for u in range(k+1):
            v = k-u
            if (a*u+b*v)%d:
                continue
            traces.append((u,v,(-1)**(k-1)*d*comb(k,u)))
            t = sum(c*D.get((u-i,v-j),0) for i,j,c in traces if i<=u and j<=v)
            assert t%k==0
            D[u,v] = t//k
            if t:
                result.append((u,v,t//k))
    return result


@cache
def power_sums(e,r,s):
    h = gcd(e,r,s)
    d = e//h
    i,j = representatives(d)[r//h,s//h]
    return h,newton(d,i,j)


def norm(e,r,s):
    h,terms = power_sums(e,r%e,s%e)
    D = 1+sum(c << ((u*r+v*s)//e) for u,v,c in terms)
    assert D%2
    return abs(D)**h


def move(e,w,j):
    # Multiplication by X^j modulo X^e-2.
    u = [0]*e
    for i,x in enumerate(w):
        u[(i+j)%e] = x << ((i+j)//e)
    return u


def inverse(e,steps):
    # Solve directly in Q[X]/(X^e-2) by pseudo-Euclidean division.
    def trim(f):
        while f and not f[-1]:
            f.pop()
        return f

    def subtract(f,a,g,b,d):
        h = [a*x for x in f]+[0]*max(0,len(g)+d-len(f))
        for i,y in enumerate(g):
            h[i+d] -= b*y
        return trim(h)

    unit = [1]+[0]*(e-1)
    G = [sum(z) for z in zip(unit,*(move(e,unit,k) for k in steps))]
    f,u = [-2]+[0]*(e-1)+[1],[]
    g,v = trim(G),[1]
    while len(g)>1:
        while len(f)>=len(g):
            a,b,d = g[-1],f[-1],len(f)-len(g)
            f = subtract(f,a,g,b,d)
            u = subtract(u,a,v,b,d)
            h = gcd(*f,*u)
            if h>1:
                f = [x//h for x in f]
                u = [x//h for x in u]
        assert f
        f,g,u,v = g,f,v,u
    h = gcd(g[0],*v) * (1 if g[0]>0 else -1)
    D = g[0]//h
    w = [x//h for x in v]+[0]*(e-len(v))
    assert len(w)==e and gcd(D,*w)==1 and D%2
    assert [sum(z) for z in zip(w,*(move(e,w,k) for k in steps))] == [D]+[0]*(e-1)
    # A linear combination of entries of w congruent to 1 modulo D
    # determines the only possible multiplier at every factor of D.
    common, lam = D,0
    shifted = move(e,w,1)
    for x,y in zip(w,shifted):
        h = gcd(common,x)
        if h<common:
            k = pow(x//h,-1,common//h)
            t = (h-k*x)//common
            assert t*common+k*x == h
            common,lam = h,(t*lam+k*y)%D
    assert common==1
    Q = gcd(D,*(x*lam-y for x,y in zip(w,shifted)))
    assert Q==1 or pow(lam,e,Q)==2%Q
    return D,w,Q,lam


def visible(e,gaps):
    # A path of minimum cost on e vertices uses at most e-1 steps.
    for d in sorted(set(gaps)):
        if d%e == 0 or gaps.count(d)>1:
            continue
        best = [0]+[d+1]*(e-1)
        for _ in range(e-1):
            old = best[:]
            for z in gaps:
                if z>=d:
                    continue
                for i,x in enumerate(old):
                    if x+z < best[(i+z)%e]:
                        best[(i+z)%e] = x+z
            if old==best:
                break
        if best[d%e]>d:
            yield d


def classify(e,a,r,s,data):
    D,w,Q,lam = data
    if a==1:
        N = D
        while N%3==0:
            N //= 3
        if N>1:
            return 'C'
    if Q>1 and pow(lam,a,Q)!=1:
        return 'B'
    vector = [x-y for x,y in zip(move(e,w,a),w)]
    density = sum(gcd(x,D) for x in vector if x%D)
    if 0<2*density<D:
        return 'G'
    b,c = r+a,s+a
    if (b,c)==(2*a,3*a):
        return 'P'
    if e%a==0 and a>2 and r==c-b:
        assert gcd(a,r)==1
        return 'L'
    if e%a==0 and len({0,b%a,c%a})==3:
        if {r,s} <= set(visible(e,(b,c,r,s))):
            return 'F'
    return 'Z'


def survivors(e,r,s):
    for a in range(1,2*e):
        if gcd(e,a,r,s)>1 or len({0,a%e,(r+a)%e,(s+a)%e})<4:
            continue
        if e%a==0 or (gcd(a,e)==1 and r%a==0 and
                      any((s-y)%a==0 and y<s-r for y in (0,e,2*e))):
            yield a


def pairs(e):
    if e>=25:
        groups = {}
        for h in range(2,5*e):
            for k in range(1,min(h,4)):
                if len({0,1,k+1,(h+1)%e})!=4:
                    continue
                for a in range(1,min(2*e-1,(5*e-1)//h)+1):
                    if gcd(e,a)!=1:
                        continue
                    r = a*k
                    for s in range(a*h,min(5*e,a*h+3*e),e):
                        groups.setdefault((r,s),set()).add(a)
        for (r,s),options in groups.items():
            yield r,s,options
        return
    for s in range(2,e*(22*e).bit_length()+1):
        if s%e==0:
            continue
        limit = (22*e-1)>>(s//e)
        for r in range(max(1,s-5*e+1,s-limit if limit<e else 1),s):
            if r%e==0 or (s-r)%e==0:
                continue
            assert (min(e,s-r)<<(s//e))<22*e
            yield r,s,survivors(e,r,s)


def sieve(e):
    primes = prod(p for p in range(2,2*e+1) if all(p%j for j in range(2,p)))
    C = Counter()
    paths = set()
    for r,s,options in pairs(e):
        C['pairs'] += 1
        D = norm(e,r,s)
        while (h:=gcd(D,primes))>1:
            D //= h
        if D != 1:
            C['large_prime'] += 1
            continue
        C['smooth'] += 1
        data = inverse(e,(r,s))
        assert norm(e,r,s)%data[0]==0
        for a in options:
            C['candidates'] += 1
            code = classify(e,a,r,s,data)
            C[code] += 1
            if code=='Z':
                paths.add((e,a,a+r,a+s))
    power_sums.cache_clear()
    newton.cache_clear()
    representatives.cache_clear()
    return C,paths


def check_torus(e,a,b,c,row):
    m,q,j = (int(row[k]) for k in ('m','q','j'))
    assert m>1 and m%2==1 and 0<=q<e and j in [0,1]
    D,p,_,_ = inverse(e,(a,b,c))
    assert D==m
    w = [p[0]]+[2*x for x in p[:0:-1]]
    def R(x):
        return [sum(x[(i+z)%e]*2**((i+z)//e) for z in (0,a,b,c)) for i in range(e)]
    assert R(w)==[m]+[0]*(e-1)

    def shift(v):
        return v[1:]+[2*v[0]%m]

    u = w
    for _ in range(q):
        u = shift(u)
    delta = [(x+j*y)%m for x,y in zip(w,u)]
    # Apply (T-I)^(-1) = I+T+...+T^(e-1) directly.
    v = [0]*e
    power = delta
    for _ in range(e):
        v = [(x+y)%m for x,y in zip(v,power)]
        power = shift(power)
    mid = [(x+y)%m for x,y in zip(v,w)]
    last = [(x+j*y)%m for x,y in zip(mid,u)]
    assert last==shift(v)
    for z in (v,mid,last):
        assert all(z) and all(x%m==0 for x in R(z))


def check_binary(e,a,b,c,row):
    k = int(row['k'])
    I = (0,a,b,c)
    full = (1<<e)-1

    def mono(y):
        ones,zeros = full,full
        for t in I:
            h = t%e
            col = ((y>>h)|(y<<(e-h)))&full
            ones &= col
            zeros &= full^col
        return ones|zeros

    if k:
        assert 0<k<e and gcd(k,e)==1
        assert not any(row[key] for key in ('y','bit','steps'))
        positions = {x*k%e for x in I}
        gaps = {i:min((j-i)%e for j in positions if j!=i) for i in positions}
        G = max(gaps.values())
        p, = (i for i in positions if gaps[i]==G)
        assert 2*G<e
        index = lambda u:u*pow(k,-1,e)%e
        y = sum(1<<index(p+i) for i in range(G))
        bit = index(p)
        steps = [index(p-j+i) for j in range(1,k+1) for i in (0,G)]
    else:
        y,bit = int(row['y']),int(row['bit'])
        steps = list(map(int,row['steps'].split()))
    assert 0<=bit<e and 0<=y<=full and mono(y)==0
    assert mono(y^(1<<bit))==1
    target = (y>>1)|((y&1)<<(e-1))
    for j in steps:
        assert 0<=j<e
        y ^= 1<<j
        assert mono(y)==0
    assert y==target


def coefficients(e,c,a,b):
    # Differentiate (1-a*z)^(-2c) (1-b*z)^(-2e) and clear its denominator.
    values = [1]
    for j in range(1,e+1):
        numerator = (2*c*a+2*e*b+(j-1)*(a+b))*values[-1]
        if j>1:
            numerator -= (2*(c+e)+j-2)*a*b*values[-2]
        assert numerator%j==0
        values.append(numerator//j)
    return values


def betti(e,c):
    # Collect the binomial transform by raw index e-u. Its weight is
    # sum_{j=0}^u (-1)^j binom(2*c+3*e-u+j,j).
    raw,pos = coefficients(e,c,2,3),coefficients(e,c,1,2)
    weight,term,value = 1,1,raw[e]
    for u in range(1,e+1):
        term = -(2*c+3*e+2-u)*term//u
        weight = 2*weight+term
        value += weight*raw[e-u]
        if e<=12:
            assert weight==sum((-1)**j*comb(2*c+3*e-u+j,j) for j in range(u+1))
    assert value==sum(pos[e::-2])
    H = (4**c)*(9**e)*value+e%2
    den = (1<<e)*(25**c)
    assert (H-1)*den<=243**e*144**c<den*(1<<(7*e+3*c))

def check_moves(e):
    # Reconstruct independent covering sets in step-a order.
    if e<25:
        return 0
    tests = 0
    for k in range(4,2*e):
        if k%e in (0,e-1):
            continue
        mask = (1<<e)-1
        def valid(A):
            word = sum(1<<i for i in A)
            shift = k%e
            assert word&(((word<<shift)|(word>>(e-shift)))&mask)==0
            z = sorted(A)
            assert max(b-a for a,b in zip(z,z[1:]+[e+z[0]]))<=k

        if k>=e:
            h = next(j for j in range(1,e) if gcd(e,j)==1 and (k+j)%e and (k-j)%e)
            valid({0})
            valid({0,h})
            valid({h})
            tests += 1
            continue
        if k==4:
            m = e//3+1
            h = 3*m-e
            gaps = [2 if j%2==0 and j<2*h else 3 for j in range(m)]
            order = [*range(2*h-2,m-2)]
            for i in reversed(range(h-1)):
                order += [2*i,2*i+1]
            order += [m-2,m-1]
        elif k>=(e+1)//2+2:
            gaps = [e//2,e-e//2]
            order = [0,1]
        else:
            L,H = k//2+1,k-1
            m = e//H+1
            assert m*L<e<m*H
            if k<=10:
                assert L*H<=20*(H-L)
            else:
                assert 3*L<2*H
            q,r = divmod(e,m)
            gaps = [q+(i<r) for i in range(m)]
            prior = [set() for _ in gaps]
            for i,t in enumerate(gaps):
                if t==L:
                    prior[i-1].add(i)
                elif t==H:
                    prior[i].add((i-1)%m)
            order = []
            waiting = set(range(m))
            while waiting:
                j = min(i for i in waiting if prior[i].isdisjoint(waiting))
                order.append(j)
                waiting.remove(j)

        assert sum(gaps)==e and sorted(order)==list(range(len(gaps)))
        sites = []
        t = 0
        for d in gaps:
            t = (t+d)%e
            sites.append(t)
        A = set(sites)
        valid(A)
        for j in order:
            p,q = sites[j],(sites[j]+1)%e
            assert p in A and q not in A
            A.add(q)
            valid(A)
            A.remove(p)
            valid(A)
        assert A=={(i+1)%e for i in sites}
        tests += 1
    return tests


def verify_degree(data):
    e,row,records = data
    C,pending = sieve(e)
    assert C==Counter({k:int(v) for k,v in row.items() if k!='e'}), (e,C,row)
    count = Counter()
    count['moves'] = check_moves(e)
    for row in records:
        case = tuple(int(row[k]) for k in ('e','a','b','c'))
        pending.remove(case)
        check_torus(*case,row)
        check_binary(*case,row)
        count['arc' if int(row['k']) else 'steps'] += 1
        count['extra'] += int(row['j'])
    assert not pending
    limit = 7*e if e>=25 else e*(2+(22*e-1).bit_length())
    for c in range(3,limit-1):
        betti(e,c)
        count['Betti'] += 1
    print(f'e={e}  {C["pairs"]:,} pairs  {len(records)} paths',flush=True)
    return C,count


def main():
    from multiprocessing import Pool
    import os
    with Path('sieve.csv').open() as f:
        rows = list(csv.DictReader(f))
    assert [int(row['e']) for row in rows]==list(range(8,129))
    records = {int(row['e']):[] for row in rows}
    with Path('paths.csv').open() as f:
        for row in csv.DictReader(f):
            records[int(row['e'])].append(row)
    tasks = [(int(r['e']),r,records[int(r['e'])]) for r in reversed(rows)]
    totals = Counter()
    count = Counter()
    with Pool(int(os.environ.get('JOBS',min(6,os.cpu_count() or 1)))) as pool:
        for sieve_counts,path_counts in pool.imap_unordered(verify_degree,tasks):
            totals.update(sieve_counts)
            count.update(path_counts)
    assert totals==Counter(pairs=601811,large_prime=600049,smooth=1762,candidates=2899,
                           C=859,B=662,G=539,P=128,L=63,F=86,Z=562)
    assert count==Counter(Betti=58186,moves=15184,arc=538,steps=24,extra=3)
    print('Sieve',dict(sorted(totals.items())))
    print('Paths',dict(sorted(count.items())))


if __name__=='__main__':
    main()
