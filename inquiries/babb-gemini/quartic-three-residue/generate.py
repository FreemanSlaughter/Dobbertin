#!/usr/bin/env python3
"""Rebuild the three-residue sieve and collision certificates in the current directory."""
import csv
from collections import Counter
from functools import cache
from heapq import heappush, heappop
from math import gcd, factorial


@cache
def determinant_terms(e, r, s):
    # Adjugate expansion. Exponents are evaluated only after collecting terms.
    adj = {(0,0):1}
    terms = []
    for degree in range(1,e+1):
        for i in range(degree+1):
            j = degree-i
            v = adj.get((i-1,j),0)+adj.get((i,j-1),0)
            coefficient = 0
            if (r*i+s*j)%e == 0:
                assert e*v % degree == 0
                coefficient = e*v//degree
                if coefficient:
                    terms.append((i,j,coefficient))
            adj[i,j] = coefficient-v
    return terms


def determinant(e,r,s):
    return abs(1+sum(x << ((r*i+s*j)//e)
                     for i,j,x in determinant_terms(e,r%e,s%e)))


def column(e,offsets):
    # Fraction-free elimination for a primitive integral inverse column.
    matrix = [[0]*(e+1) for _ in range(e)]
    for i in range(e):
        for j in offsets:
            matrix[i][(i+j)%e] += 1 << ((i+j)//e)
    matrix[0][e] = 1
    old = 1
    for i in range(e-1):
        if not matrix[i][i]:
            k = next(k for k in range(i+1,e) if matrix[k][i])
            matrix[i],matrix[k] = matrix[k],matrix[i]
        pivot = matrix[i][i]
        for j in range(i+1,e):
            x = matrix[j][i]
            for k in range(i+1,e+1):
                matrix[j][k] = (pivot*matrix[j][k]-x*matrix[i][k])//old
        old = pivot
    det = abs(matrix[-1][-2])
    w = [0]*e
    for i in reversed(range(e)):
        w[i] = (det*matrix[i][e]-sum(matrix[i][j]*w[j]
                                    for j in range(i+1,e)))//matrix[i][i]
    g = gcd(det,*w)
    m = det//g
    w = [x//g for x in w]
    assert [sum(w[(i+j)%e] << ((i+j)//e) for j in offsets)
            for i in range(e)] == [m]+[0]*(e-1)
    shifted = w[1:]+[2*w[0]]
    h = gcd(m,*(w[i]*shifted[j]-w[j]*shifted[i] for i in range(e) for j in range(i)))
    return det,m,w,h


def exposed(e,d,values):
    if d%e == 0 or values.count(d)>1:
        return False
    seen = set()
    queue = [(0,0)]
    while queue:
        cost,i = heappop(queue)
        if i in seen:
            continue
        seen.add(i)
        if i == d%e:
            return False
        for j in values:
            if j<d and cost+j<=d:
                heappush(queue,(cost+j,(i+j)%e))
    return True


def exact_tests(e,a,b,c,N):
    if a == 1:
        x = N
        while x%3 == 0:
            x //= 3
        if x>1:
            return 'C'
    det,D,w,h = column(e,(0,b-a,c-a))
    assert det == N
    for d in (a,b,c):
        if not exposed(e,d,(a,b,c)):
            continue
        costs = []
        for j in {a,d}:
            costs.append([gcd(D,(w[(i+j)%e]<<((i+j)//e))-w[i]) for i in range(e)])
        if all(any(k%h for k in row) for row in costs):
            return 'B'
        if all(min(row)<D for row in costs) and 2*sum(
                k for row in costs for k in row if k<D) < D:
            return 'G'
    gaps = (b-a,c-a,b,c)
    if e%a and any(j%a and exposed(e,j,gaps) for j in gaps):
        return 'A'
    return 'X'


@cache
def removable(e,d):
    return factorial(4*e)*((1 << (d//gcd(e,d)))-1)


def sieve(e):
    kappa = 2*e*e+5*e
    L = ((16*e*kappa)**(2*e)).bit_length()-1
    divisors = [{d for d in range(1,t+1) if not t%d and (d%e or d==e)}
                for t in range(L+1)]
    J = [1<<((t+e-1)//e) for t in range(L+1)]
    V = [0]+[min(1+J[a],3*J[a//2]) if e%a else 1 for a in range(1,L+1)]
    counts = Counter()
    residual = []
    for r in range(1,L):
        base = divisors[e] | divisors[r]
        R = r%e
        for s in range(r+1,L+1):
            g = gcd(e,r,s)
            U = ((1<<(s//e))*min(s-r,e))//(2*e)-1
            options = base if R else base | divisors[s] | {s-r}
            if R and s%e and s%e != R:
                possible = [a for a in options if a==e or (a+r)%e==0 or (a+s)%e==0]
            elif R or s%e:
                possible = [a for a in options if a%e and (a+r)%e and (a+s)%e]
            else:
                continue
            det = None
            for a in possible:
                if g>1 and gcd(a,g)>1:
                    continue
                b,c = a+r,a+s
                d = b if a==e else a
                cutoff = ((2*e+1)*e+4*e*min(1+2*J[r],3+J[s-r]) if a==e else kappa*V[a])
                if U > cutoff:
                    counts['size'] += 1
                    continue
                if det is None:
                    det = determinant(e,r,s)
                N = det
                mask = removable(e,d)
                while (q:=gcd(mask,N)) != 1:
                    N //= q
                if N>1:
                    counts['prime'] += 1
                    continue
                outcome = exact_tests(e,a,b,c,det)
                counts[outcome] += 1
                if outcome == 'X':
                    residual.append((a,b,c))
    return L,counts,sorted(residual)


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
        while queue and len(paths)<5000:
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
                    return y,j,route
    raise ArithmeticError((e,sites))


def odd(v):
    return abs(v)//(v & -v)


def width(A,n,k):
    S = set()
    for i in A:
        S.symmetric_difference_update([(i*k)%n])
    if not S:
        return n
    residues = sorted(S)
    return n-max(y-x for x,y in zip(residues,residues[1:]+[residues[0]+n]))


def sparse(e,offsets,w,m):
    exps = [w[j%e]<<(j//e) for j in offsets]
    A = set()
    for bits in range(1,15):
        t = sum(x for j,x in enumerate(exps) if bits>>j & 1)
        A.symmetric_difference_update([t])
    groups = sorted(set(odd(x) for x in [m-w[0],*w]))
    total = 0
    multipliers = []
    for n in groups:
        value,k = min((width(A,n,k),k) for k in range(1,min(1000,n)+1) if gcd(k,n)==1)
        total += value
        multipliers.append(k)
    L = max(A)-min(A)
    assert 3*total<L
    return L,total,multipliers


def numbers(values):
    return ' '.join(map(str,values))


def record(e,a,b,c):
    I = (0,a,b,c)
    _,m,w,h = column(e,I)
    assert h>1 and all(j%h for j in w)
    sites = sorted({j%e for j in I})
    fixed = [e,a,b,c,m,numbers(w),h]
    if e%2 == 0 and any((j+e//2)%e in sites for j in sites):
        p = next(j for j in sites if j+e//2 in sites)
        q = next(j for j in sites if j not in (p,p+e//2))
        y = sum(1<<((p+i)%e) for i in range(1,e//2+1))
        j = p if y>>q&1 else p+e//2
        other = p+e//2 if j==p else p
        L,total,multipliers = sparse(e,I,w,m)
        return [*fixed,'meet',y,j,other,L,total,numbers(multipliers)]
    y,j,steps = flip_path(e,sites)
    return [*fixed,'flip',y,j,numbers(steps),'','','']


def main():
    with open('sieve.csv','w') as table,open('paths.csv','w') as cert:
        summary = csv.writer(table,lineterminator='\n')
        paths = csv.writer(cert,lineterminator='\n')
        keys = ['size','prime','C','B','G','A','X']
        summary.writerow(['e','S','candidates',*keys])
        paths.writerow(['e','a','b','c','m','w','h','kind','y','bit','steps',
                        'span','total_width','multipliers'])
        for e in range(8,25):
            L,C,residual = sieve(e)
            summary.writerow([e,L,sum(C.values()),*(C[k] for k in keys)])
            for a,b,c in residual:
                paths.writerow(record(e,a,b,c))
            print(f'e={e}  {sum(C.values()):,} candidates  {len(residual)} paths',flush=True)


if __name__ == '__main__':
    main()
