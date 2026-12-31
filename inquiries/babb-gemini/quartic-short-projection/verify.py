#!/usr/bin/env python3
"""Reconstruct the short projections and all strict inequalities."""
import csv
import math
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from pathlib import Path

if not __debug__:
    raise SystemExit("This verifier requires assertions. Remove -O.")
ROOT = Path(__file__).resolve().parent


def prime(n):
    return n > 1 and all(n % i for i in range(2, math.isqrt(n)+1))


def threshold(p):
    if p <= 5:
        return 30000
    if p <= 17:
        return max(700*p**2,56*p**3)
    if p == 19:
        return 49*p**3
    return p * (500 if p <= 41 else 180)


def arithmetic():
    assert 5**64 < 2**153
    assert F(11,13) + F(104,700) < 1
    assert (11 + 8*F(11,4))**2 / F(11,4) == 396 < 700
    assert 98*F(151,16)/6400000 + F(996,1000) < 1
    orders = 0
    for p in range(3,98):
        if not prime(p):
            continue
        m = threshold(p)
        assert m > 63*p
        if p <= 19:
            assert m >= 700*p*p
            if p <= 5:
                assert 104*p*p*(9 if p == 3 else 5) < m
            else:
                assert m >= (56 if p < 19 else 49)*p**3
        for g in range(1, 5*p+1 if p <= 19 else 10):
            orders += 1
            if p <= 5 or g <= 4:
                assert m > 8*p*g*g
            elif g % p == 0:
                assert g % (p*p) and m > 8*p*p*g
            else:
                assert m > 8*p*g
                assert F(1,8*p) <= F(1,g)
                assert F(151,128*p) + F(4,5) < 1
    maxima = {}
    for r in range(2,99):
        p = min(i for i in range(2, r+1) if r % i == 0)
        assert prime(p)
        assert 6400000 >= 14*r
        if p != 2:
            key = next(a for a in (5,17,19,41,97) if p <= a)
            maxima[key] = max(maxima.get(key,(0,0)),(r*threshold(p),r))
            assert 6400000 >= r*threshold(p)
    assert maxima == {5:(2850000,95),17:(4677176,17),19:(6385729,19),
                      41:(840500,41),97:(1693620,97)}
    print("Order checks",orders,"ascent maximum",max(maxima.values()))


def grid():
    limits = {19:(F(4,19),F(1,19),18),23:(F(4,23),F(5,23),10),
              43:(F(6,43),F(7,43),10)}
    costs = {(19,0):980,(23,0):998,(43,0):814,(23,5):991,(43,5):988}
    attained = Counter()
    tests = 0
    for p in range(19,98):
        if not prime(p):
            continue
        key = 19 if p == 19 else 23 if p <= 41 else 43
        upper1, upper2, d0 = limits[key]
        for beta in range(p):
            choices = [(a,(a*beta+p//2) % p - p//2) for a in range(1,p//2+1)]
            if beta:
                x = min(max(a,abs(b)) for a,b in choices)
                assert F(x,p) <= upper1
                attained[key,1] = max(attained[key,1],F(x,p))
                tests += 1
            if p != 19 or beta in (0,1):
                y = min(max(a,b)-min(0,b) for a,b in choices)
                assert F(y,p) <= upper2
                attained[key,2] = max(attained[key,2],F(y,p))
                tests += 1
        m = threshold(p)
        alpha = m//p
        assert m == alpha*p and d0 <= p
        assert 11*p*(d0-1) + F(4*m,9) < m
        assert 9*p < F(m,5)
        for d in range(d0, 9*p+1):
            loss = 0 if 5*d < 2*alpha else 5
            if loss:
                assert key != 19
                D = F(2*alpha,5)
                delta = F(9,2*alpha)
            else:
                D = d0
                delta = F(1,5*p) if key != 19 else F(9,2*alpha)
                assert F(p*d,2) < F(m,5)
            assert D <= d and F(d,2*m) <= delta and loss+2 <= d
            w1 = upper1 + F(loss+1,2*D) + F(1,9*p)
            w2 = max(upper2, upper2/2+F(loss+2,2*D)+F(1,9*p)) + delta
            assert F(151,16)*delta+4*max(w1,w2) < F(costs[key,loss],1000)
    for key, (u,v,d0) in limits.items():
        assert (attained[key,1], attained[key,2]) == (u,v)
    print("Grid minima",tests)



@lru_cache(None)
def upper_exp(x):
    # Characterize the upper dyadic by two consecutive powers.
    x = F(x)
    assert x >= 0
    unit = 1 << 40
    target = 1 << (40*x.denominator+x.numerator)
    lo, hi = 0, unit << math.ceil(x)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**x.denominator < target:
            lo = mid
        else:
            hi = mid
    assert lo**x.denominator < target <= hi**x.denominator
    return F(hi,unit)


def below(value, exponent):
    exponent = F(exponent)
    assert exponent > 0
    return value**exponent.denominator < (1 << exponent.numerator)


def entries(kind, slope):
    q = upper_exp(abs(slope))
    if kind == 1:
        return (1,1,q,q)
    return (1,1,2,q) if slope > 0 else (1,q,q,2*q)


def phi(kind, a, k, bound):
    # Test Phi(a,k) < bound using a directed upper estimate.
    z = sum(entries(kind,F(k,a)))
    return below(z, (F(bound,a)-F(23,16))/4)


def wide(a,k,x,y):
    return 700*(y-x) > (abs(k)+a*x)*(abs(k)+a*y)


def moment_coefficients():
    terms = {k: math.factorial(sum(k)) // math.prod(math.factorial(i) for i in k)
             for k in product(range(3),repeat=4) if sum(k)}
    square = Counter()
    for i,u in terms.items():
        for j,v in terms.items():
            square[tuple(a+b for a,b in zip(i,j))] += u*v
    result = {}
    for k,v in square.items():
        m = sum(k)-4
        mean = F(1) if not m else F(500,693*m)*(F(2)**m-F(2)**(-m))
        assert mean > 0
        result[k] = v*v*mean
    return result


def moments():
    groups = moment_coefficients()

    def value(q,tau):
        return sum(v*tau**(2*sum(k)-8)*math.prod(r**(2*i) for r,i in zip(q,k))
                   for k,v in groups.items())

    for a,k in ((1,-10),(2,-8),(3,-6),(4,8)):
        assert k % a == 0
        q = 2**(abs(k)//a)
        z = (3+q) if k > 0 else (4*q)
        assert below(z,(F(49,a)-F(1,19))/4)
    for a,k,j in ((3,-5,6),(3,10,8),(4,6,12),(4,7,11)):
        assert k % a
        assert below(value(entries(2,F(k,a)), F(j,100)),F(98,a))
    assert wide(2,-9,F(3,2),2)
    for s in (F(3,2),F(2)):
        assert below(value(entries(2,s),F(1,10)), 2*(9+2*s))
    assert wide(4,9,8,16)
    assert F(1,19)+8 < 9
    assert value((F(1,256),1,1,2),F(1,5)) < 2**18
    return {(1,-10),(2,-8),(3,-6),(4,8),(3,-5),(3,10),(4,6),(4,7),
            (2,-9),(4,9)}


def lattice():
    intervals = [(F(a),F(b)) for a,b in ((F(1,4),F(1,2)),(F(1,2),1),
                                          (1,2),(2,3),(3,4),(4,5),(6,8))]
    counts = Counter()
    for kind, bound in ((1,56),(2,56),(2,49)):
        leftover = set()
        for a in range(1,5):
            for k in range(-12,13):
                if not k:
                    continue
                if phi(kind,a,k,bound):
                    counts["direct"] += 1
                    continue
                sign = 1 if k < 0 else -1
                for x,y in intervals:
                    if wide(a,k,x,y) and all(phi(kind,1,sign*r,abs(k)+a*r)
                                               for r in (x,y)):
                        counts["neighbor"] += 1
                        break
                else:
                    leftover.add((a,k))
        if bound == 56:
            assert not leftover
        else:
            assert leftover == moments()
            counts["extra"] = len(leftover)
    print("Finite slopes",dict(counts))



def check_cover():
    # The uncertainty is h for odd differences and 2h for even differences.
    masks = []
    for depth in range(15):
        n = 1 << depth
        half = []
        for i in range(n+1):
            radius = 2 - i % 2
            mask = 0
            for h in range(1,99):
                displacement = (h*i+n) % (2*n) - n
                if 1000*(abs(displacement)+radius*h) < 498*n:
                    mask |= 1 << (h-1)
            half.append(mask)
        masks.append(half + half[-2:0:-1])
    nodes = [(0,0,0,0)]
    levels = [[0,0,0,0] for _ in masks]
    witness = [0]*99
    children = tuple(product(range(2),repeat=3))
    while nodes:
        d,x,y,z = nodes.pop()
        assert d <= 14
        n = 1 << d
        row = levels[d]
        row[0] += 1
        if (x > y+1 or y > z+1 or 4*z > 3*n or x+z > n or
                y+z-x > n+1 or 2*z-y > n+1 or x+y > z+1):
            row[1] += 1
            continue
        m = masks[d]
        bits = (m[2*x+1] & m[2*y+1] & m[2*z+1] & m[2*(x-y)]
                & m[2*(x-z)] & m[2*(y-z)])
        if bits:
            row[2] += 1
            witness[(bits & -bits).bit_length()] += 1
        else:
            row[3] += 1
            for i,j,k in children:
                nodes.append((d+1,2*x+i,2*y+j,2*z+k))

    def certificate(name):
        with (ROOT/name).open(newline="",encoding="ascii") as fh:
            return [tuple(map(int,row.values())) for row in csv.DictReader(fh)]

    assert certificate("cover.csv") == [(d,*r) for d,r in enumerate(levels)]
    assert certificate("multipliers.csv") == list(enumerate(witness[1:],1))
    assert levels[14] == [840,0,840,0]
    assert sum(r[2] for r in levels) == sum(witness)
    print("Dyadic boxes",sum(r[0] for r in levels),"certified",sum(witness))


if __name__ == "__main__":
    arithmetic()
    grid()
    lattice()
    check_cover()
    print("PASS")
