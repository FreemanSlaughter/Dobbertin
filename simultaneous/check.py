#!/usr/bin/env python3
"""Test the simultaneous comparison theorem on paths/extra.py residual CSVs.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
import csv
from fractions import Fraction as Q
from pathlib import Path
import sys


def multiply(u, v):
    out = [0, 0, 0]
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            out[(i+j) % 3] += x*y * (2 if i+j >= 3 else 1)
    return tuple(out)


def matches(a, b, c, den):
    """Yield all (d, A, inverted, method) for (a+b*theta+c*theta^2)/den."""
    assert den and (b or c)
    z = a-den
    norm = z**3 + 2*b**3 + 4*c**3 - 6*z*b*c
    r, y, x = (Q(den*v,norm) for v in (z*z-2*b*c, 2*c*c-z*b, b*b-z*c))
    for inv, u in enumerate(((r,y,x),(-1-r,-y,-x))):
        if not all(u) or not u[0]+1:
            continue
        for h in (1,2):
            step = u[h]/u[0]
            if step <= 0 or step.denominator != 1:
                continue
            z = step.numerator
            if z & (z-1) or 2*z*u[3-h] != 1+u[0]:
                continue
            d = 3*(z.bit_length()-1) + h
            m = 1 << d
            A = (m-1)*u[0]-1
            N,J = A.numerator, A.denominator
            if not (N%2 and J%2) or A == -1:
                continue
            t = (N+J) & -(N+J)
            # Independent check by cross multiplication in Q[theta].
            S = (0,z,0) if h == 1 else (0,0,z)
            S2 = multiply(S,S)
            assert multiply(S2,S) == (m,0,0)
            P, T = ((N,J*y,J*x) for _,y,x in (S2,S))
            if inv:
                P,T = T,P
            assert multiply((a,b,c),T) == multiply((den,0,0),P)
            assert t >= 2 and (N+J)//t % 2 and (N+m*J)%2
            if N+m*J != (N+J)//t:
                method = 'divided difference'
            elif J > 1:
                method = 'translated'
            else:
                method = 'contracted'
            yield d,A,bool(inv),method


def classify(a,b,c,den):
    """Return a proof witness, or None when the theorem does not apply."""
    return next((v for v in matches(a,b,c,den) if v[-1]!='contracted'), None)


def run(filename, verbose=False):
    counts = Counter()
    seen = set()
    with Path(filename).open(newline='') as f:
        for row in csv.reader(f):
            key = tuple(map(int,row[:4]))
            found = list(matches(*key))
            if not found:
                continue
            assert key not in seen
            seen.add(key)
            d,A,inv,method = classify(*key) or found[0]
            counts[row[-1],method] += 1
            if verbose:
                print(*key, 'd',d, 'A',A, 'invert',int(inv), method)
    print(Path(filename).name)
    for (label,method),count in sorted(counts.items()):
        print(f'{label:12} {count:4d}  {method}')
    print('Covered',sum(v for (_,method),v in counts.items() if method!='contracted'))


if __name__ == '__main__':
    files = [s for s in sys.argv[1:] if s != '-v']
    if not __debug__ or not files:
        raise SystemExit('Use python3 check.py [-v] residual.csv [...] with assertions enabled.')
    for file in files:
        run(file, '-v' in sys.argv)
