#!/usr/bin/env python3
"""Independent standard-library verification of sieve.csv and paths.csv."""
import csv
from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, gcd, prod
from pathlib import Path

if not __debug__:
    raise SystemExit('Assertions are required. Run without -O.')


@cache
def traces(e,r,s):
    # Each surviving summand of tr((T^r+T^s)^j) is a scalar times I.
    terms = []
    for j in range(1,e+1):
        row = [(i,j-i,e*comb(j,i)) for i in range(j+1)
               if (r*i+s*(j-i))%e == 0]
        if row:
            terms.append((j,row))
    return terms


def norm(e,r,s):
    # Newton identities, applied numerically at each pair of gaps.
    powers = [(j,(-1)**(j-1)*sum(x << ((r*i+s*k)//e) for i,k,x in row))
              for j,row in traces(e,r%e,s%e)]
    values = [1]
    for t in range(1,e+1):
        x = sum(v*values[t-j] for j,v in powers if j<=t)
        assert x % t == 0
        values.append(x//t)
    N = abs(sum(values))
    assert N%2 == 1
    return N


def move(e,w,j):
    # Multiplication by X^j modulo X^e-2.
    u = [0]*e
    for i,x in enumerate(w):
        u[(i+j)%e] = x << ((i+j)//e)
    return u


def inverse(e,r,s):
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
    G = [x+y+z for x,y,z in zip(unit,move(e,unit,r),move(e,unit,s))]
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
    assert [x+y+z for x,y,z in zip(w,move(e,w,r),move(e,w,s))] == [D]+[0]*(e-1)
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


def classify(e,a,r,s,N):
    b,c = a+r,a+s
    D,w,Q,lam = inverse(e,r,s)
    assert N%D==0
    if a==1:
        t = D
        while not t%3:
            t //= 3
        if t>1:
            return 'C'
    for d in visible(e,(a,b,c)):
        if Q>1 and pow(lam,d,Q)!=1 and pow(lam,a,Q)!=1:
            return 'B'
        value = 0
        for j in {a,d}:
            v = [x-y for x,y in zip(move(e,w,j),w)]
            if not any(x%D for x in v):
                break
            value += sum(gcd(D,x) for x in v if x%D)
        else:
            if 2*value<D:
                return 'G'
    if e%a and any(j%a for j in visible(e,(r,s,b,c))):
        return 'A'
    return 'X'


def strip(N,x):
    while (h:=gcd(N,x))>1:
        N //= h
    return N


def check_sieve(row):
    e = int(row['e'])
    S = int(row['S'])
    kappa = 2*e*e+5*e
    assert (1<<S) <= (16*e*kappa)**(2*e) < (1<<(S+1))
    small = prod(p for p in range(2,4*e+1) if all(p%q for q in range(2,p)))
    divisors = [set() for _ in range(S+1)]
    for a in range(1,S+1):
        if a>e and a%e==0:
            continue
        for b in range(a,S+1,a):
            divisors[b].add(a)
    J = [1<<(0 if i==0 else 1+(i-1)//e) for i in range(S+1)]
    V = [0]+[1 if e%a==0 else min(1+J[a],3*J[a//2]) for a in range(1,S+1)]
    counts = Counter()
    residual = set()
    for s in range(2,S+1):
        for r in range(1,s):
            choices = divisors[e] | divisors[r]
            if not r%e:
                choices.update(divisors[s], [s-r])
            g = gcd(e,r,s)
            U = (min(e,s-r) << (s//e))//(2*e)-1
            N = None
            for a in choices:
                if a!=e and a%e==0:
                    continue
                if gcd(g,a)!=1 or len({0,a%e,(a+r)%e,(a+s)%e})!=3:
                    continue
                if a==e:
                    cutoff = e*(2*e+1+4*min(1+2*J[r],3+J[s-r]))
                else:
                    cutoff = kappa*V[a]
                if U>cutoff:
                    counts['size'] += 1
                    continue
                if N is None:
                    N = norm(e,r,s)
                    rough = strip(N,small)
                d = a+r if a==e else a
                if strip(rough,(1<<(d//gcd(d,e)))-1)>1:
                    counts['prime'] += 1
                    continue
                label = classify(e,a,r,s,N)
                counts[label] += 1
                if label=='X':
                    residual.add((e,a,a+r,a+s))
    assert counts == Counter({k:int(row[k]) for k in ('size','prime','C','B','G','A','X')})
    assert sum(counts.values()) == int(row['candidates'])
    print(f'e={e}  {sum(counts.values()):,} candidates  {len(residual)} paths',flush=True)
    return residual


def odd_part(x):
    assert x
    v = abs(x)
    while v%2 == 0:
        v //= 2
    return v


def verify_width(row,w,m,exps):
    assert exps[0]%2==1 and sorted(x%4 for x in exps[1:]) == [0,0,2]
    counts = Counter()
    for j in (1,2,3):
        counts.update(sum(values) for values in combinations(exps,j))
    support = [x for x,freq in counts.items() if freq%2]
    span = max(support)-min(support)
    assert span == int(row['span'])
    orders = sorted({odd_part(x) for x in [*w,m-w[0]]})
    coeff = list(map(int,row['multipliers'].split()))
    total = 0
    for n,k in zip(orders,coeff,strict=True):
        assert gcd(n,k)==1
        values = Counter(k*x%n for x in support)
        points = [x for x,t in values.items() if t%2]
        # Rotate each surviving point to zero and measure the remaining arc.
        total += min((max((y-x)%n for y in points) for x in points),default=n)
    assert total==int(row['total_width']) and 3*total<span


def check_path(row,pending):
    case = tuple(int(row[k]) for k in ('e','a','b','c'))
    pending.remove(case)
    e,a,b,c = case
    offsets = [0,a,b,c]
    w = list(map(int,row['w'].split()))
    m,h = int(row['m']),int(row['h'])
    assert len(w)==e and m%2==1 and m%h==0 and h>1
    vals = lambda i:[w[(i+j)%e] * 2**((i+j)//e) for j in offsets]
    assert [sum(vals(i)) for i in range(e)] == [m]+[0]*(e-1)
    assert all(gcd(x,h)==1 for x in w)
    lam = w[1]*pow(w[0],-1,h)%h
    assert gcd(lam,h)==1
    assert all((x*lam-y)%h==0 for x,y in zip(w,w[1:]+[2*w[0]]))

    def mono(y):
        return [i for i in range(e) if len({y[(i+t)%e] for t in offsets})==1]

    mask = int(row['y'])
    assert 0<=mask<2**e
    y = [(mask>>i)&1 for i in range(e)]
    Dy = y[1:]+y[:1]
    assert not mono(y) and not mono(Dy)
    bit = int(row['bit'])
    assert 0<=bit<e
    meet = y.copy()
    meet[bit] ^= 1
    assert mono(meet)==[0]
    steps = list(map(int,row['steps'].split()))
    assert all(0<=j<e for j in steps)
    if row['kind']=='flip':
        for j in steps:
            y[j] ^= 1
            assert not mono(y)
        assert y==Dy
        assert not row['span'] and not row['multipliers'] and not row['total_width']
    else:
        assert row['kind']=='meet' and len(steps)==1
        Dy[steps[0]] ^= 1
        assert Dy==meet
        verify_width(row,w,m,vals(0))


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


def betti(rows):
    checks = 0
    for row in rows:
        e = int(row['e'])
        for c in range(3,2*int(row['S'])+1):
            raw = coefficients(e,c,2,3)
            pos = coefficients(e,c,1,2)
            P = 4**c*9**e
            H = 0
            for j in range(e+1):
                a = sum((-1)**k*comb(2*c+2*e+j,k)*raw[j-k] for k in range(j+1))
                H += P*a - (j>0)*(-1)**j
            assert H == P*sum(pos[e::-2])+e%2
            # Compare with (243/2)^e*(144/25)^c and 2^(7e+3c).
            den = 2**e*25**c
            assert (H-1)*den <= 243**e*144**c < den * (1 << (7*e+3*c))
            checks += 1
    print(f'Exact Betti and cutoff comparisons: {checks:,}')


def main():
    with Path('sieve.csv').open() as fp:
        rows = list(csv.DictReader(fp))
    assert [int(row['e']) for row in rows] == list(range(8,25))
    residual = set()
    for row in rows:
        residual.update(check_sieve(row))
    assert len(residual)==75
    tally = Counter()
    with Path('paths.csv').open() as fp:
        for row in csv.DictReader(fp):
            check_path(row,residual)
            tally[row['kind']] += 1
    assert not residual and tally==Counter(flip=53,meet=22)
    totals = {k:sum(int(row[k]) for row in rows) for k in list(rows[0])[2:]}
    assert totals == dict(candidates=6837321,size=5960331,prime=875822,
                          C=363,B=277,G=436,A=17,X=75)
    print('6,837,321 candidates, 53 paths through proper lists and 22 junctions')
    betti(rows)


if __name__=='__main__':
    main()
