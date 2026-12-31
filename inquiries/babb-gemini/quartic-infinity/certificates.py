#!/usr/bin/env python3
"""Generate the binary-list and univariate specialization certificates."""
import csv
from fractions import Fraction
from itertools import product
from math import gcd, lcm
from pathlib import Path

# These need geometric arguments in addition to the grid.
CURVE = {(3,1,2,3),(3,1,3,5),(3,2,4,6),(4,1,3,6),(4,2,3,5),(6,3,5,8)}
OTHER = {(4,1,6,7),(6,1,2,3),(6,1,3,8)}


def column(e,I):
    rows = [[Fraction(0)]*(e+1) for _ in range(e)]
    rows[0][e] = Fraction(1)
    for i in range(e):
        for j in I:
            rows[i][(i+j)%e] += 1 << ((i+j)//e)
    for i in range(e):
        j = next(j for j in range(i,e) if rows[j][i])
        rows[i],rows[j] = rows[j],rows[i]
        rows[i] = [x/rows[i][i] for x in rows[i]]
        for j in range(e):
            if i != j:
                rows[j] = [x-rows[j][i]*y for x,y in zip(rows[j],rows[i])]
    m = lcm(*(r[-1].denominator for r in rows))
    return m, [int(r[-1]*m) for r in rows]


# Integers encode binary polynomials with the constant coefficient low.
def mul(a,b):
    c = 0
    while b:
        c ^= a << ((b & -b).bit_length()-1)
        b &= b-1
    return c


def divide(a,b):
    assert b
    q = 0
    while (j := a.bit_length()-b.bit_length()) >= 0:
        q |= 1 << j
        a ^= b << j
    return q,a


def exact(a,b):
    q,r = divide(a,b)
    assert not r
    return q


def rem(a,b):
    return divide(a,b)[1]


def pgcd(a,b):
    while b:
        a,b = b,rem(a,b)
    return a


def power(a,k,F):
    result = 1
    while k:
        if k & 1:
            result = rem(mul(a,result),F)
        a = rem(mul(a,a),F)
        k >>= 1
    return result


def irreducible(F):
    u = 2
    for _ in range((F.bit_length()-1)//2):
        u = rem(mul(u,u),F)
        if pgcd(F,u^2) != 1:
            return False
    return True


def data(e,I,m,w):
    exps = [w[j%e] << (j//e) for j in I]
    assert sum(exps) == m
    A = ((1 << m) | 1) << -sum(x for x in exps if x < 0)
    B = 1
    for x in exps:
        B ^= B << abs(x)
    return A,B


def regular_degree(A,B,m,w):
    E = 2
    for j in [*w,m-w[0]]:
        E ^= E << abs(j)
    assert E
    H = A^B
    assert H
    while (g := pgcd(H,E)) != 1:
        H = exact(H,g)
    return H.bit_length()-1


def flip(y,j):
    return y[:j]+(1-y[j],)+y[j+1:]


def proper_walk(start,goal,proper):
    path = {start:''}
    queue = [start]
    for y in queue:
        if y == goal:
            return path[y]
        for j in range(len(y)):
            z = flip(y,j)
            if z in proper and z not in path:
                path[z] = path[y]+str(j)
                queue.append(z)
    return None


def binary(e,I,m,w,A,B):
    p = next(t for t in range(m,1,-1)
             if m % t == 0 and all(t%u for u in range(2,t))
             and all(x%t for x in w)
             and all((x*w[1]-y*w[0]) % t == 0
                     for x,y in zip(w,w[1:]+[2*w[0]])))
    rows = [{(i+s)%e for s in I} for i in range(e)]
    def mono(y):
        return [i for i,R in enumerate(rows) if len({y[j] for j in R}) == 1]
    proper = {y for y in product((0,1),repeat=e) if not mono(y)}
    for y in sorted(proper):
        shift = y[1:]+y[:1]
        for j in sorted(rows[0]):
            z = flip(y,j)
            if mono(z) != [0]:
                continue
            bits = ''.join(map(str,y))
            route = proper_walk(y,shift,proper)
            if route is not None:
                return p,'flip',bits,j,route,''
            if sum(q!=u for q,u in zip(z,shift)) == 1:
                degree = regular_degree(A,B,m,w)
                if degree > 0:
                    k = next(i for i in rows[0] if z[i]!=shift[i])
                    return p,'meet',bits,j,str(k),degree
    raise ArithmeticError((e,I))


def specialize(A,B,P):
    d = P.bit_length()-1
    den = rem(B,P)
    if not den:
        return
    y = rem(mul(A,power(den,(1<<d)-2,P)),P)
    coeff = [1]
    for _ in range(d):
        coeff = [rem(mul(y,z),P)^k for z,k in zip(coeff+[0],[0]+coeff)]
        y = rem(mul(y,y),P)
    assert max(coeff) == 1
    Q = sum(k<<i for i,k in enumerate(coeff))
    if not irreducible(Q):
        return
    Z = 1
    u = 1
    for k in reversed(coeff[:-1]):
        u = mul(u,B)
        Z = mul(Z,A)^(u*k)
    if Z.bit_length()-1 != d*(B.bit_length()-1):
        return
    derivative = Z>>1 & (((1 << (2*Z.bit_length()))-1)//3)
    if pgcd(Z,derivative) != 1:
        return
    reciprocal = int(bin(P)[:1:-1],2)
    assert P != reciprocal
    return Q, exact(Z,mul(P,reciprocal))


def degrees(poly,d):
    factors = []
    z = 2
    i = 1
    while 2*i*d <= poly.bit_length()-1:
        for _ in range(d):
            z = rem(mul(z,z),poly)
        part = pgcd(poly,z^2)
        if part > 1:
            assert (part.bit_length()-1) % (i*d) == 0
            factors.extend([i]*((part.bit_length()-1)//(i*d)))
            poly = exact(poly,part)
            z = rem(z,poly)
        i += 1
    if poly > 1:
        factors.append((poly.bit_length()-1)//d)
    return factors


def specialize_until_done(A0,B0):
    A,B = exact(A0,3),exact(B0,3)
    L = B.bit_length()-3
    sizes = (1 << (L+1))-1
    g = L
    for P in range(9,1024,2):
        if not irreducible(P):
            continue
        item = specialize(A,B,P)
        if not item:
            continue
        Q,Z = item
        d = P.bit_length()-1
        parts = degrees(Z,d)
        assert sum(parts) == L
        new = 1
        for j in parts:
            new |= new << j
        h = gcd(g, *(j*d for j in parts))
        if (new & sizes) != sizes or g != h:
            yield P,Q,' '.join(map(str,parts))
        g = h
        sizes &= new
        if sizes == (1<<L)+1 and g == 1:
            return
    raise ArithmeticError('need more specializations')


def main():
    with Path('grid.csv').open() as fp:
        table = list(csv.DictReader(fp))
    with Path('binary.csv').open('w') as f1, Path('curves.csv').open('w') as f2:
        binaries = csv.writer(f1,lineterminator='\n')
        curves = csv.writer(f2,lineterminator='\n')
        prefix = ['e','a','b','c','m','w']
        binaries.writerow(prefix+['p','kind','bits','bit','steps','degree'])
        curves.writerow(prefix+['P','Q','degrees'])
        for row in table:
            e = int(row['e'])
            for triple in row['residual'].split():
                a,b,c = map(int,triple.split('/'))
                case = (e,a,b,c)
                if e == 2 or case in OTHER or (e%a==0 and c-b==b-a and a>=3):
                    continue
                I = (0,a,b,c)
                m,w = column(e,I)
                A,B = data(e,I,m,w)
                fields = (*case,m,' '.join(map(str,w)))
                if case in CURVE:
                    for entry in specialize_until_done(A,B):
                        curves.writerow((*fields,*entry))
                else:
                    binaries.writerow((*fields,*binary(e,I,m,w,A,B)))


if __name__ == '__main__':
    main()
