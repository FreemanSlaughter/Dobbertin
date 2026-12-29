"""Checks for ratios with P-Q=sqrt(2). Optional argument regenerates
the records with a compiled copy of intervals/hunt.cpp."""
import csv
import sys
from collections import Counter
from math import gcd
from pathlib import Path
from subprocess import run

if not __debug__:
    raise SystemExit("Assertions must be enabled")

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "projective"))
from exact import ordered_degree
from interval import verify

TAILS = {7: 3, 9: 3, 11: 5, 13: 27, 17: 9, 19: 39, 23: 33,
         25: 9, 27: 39, 29: 5, 31: 9, 37: 63, 41: 9}
PATH = ROOT / "intersection.csv"


def irreducible(n, low):
    def mod(a, b):
        while a.bit_length()>=b.bit_length():
            a ^= b << (a.bit_length()-b.bit_length())
        return a

    f = (1 << n) + low
    z = 2
    for i in range(1, n+1):
        z = mod(sum(((z>>j)&1)<<(2*j) for j in range(n)), f)
        if i < n and n%i == 0:
            u,v = f,z^2
            while v:
                u,v = v,mod(u,v)
            assert u == 1
    assert z == 2


def main():
    bounds = {}
    for a in range(75, 216, 2):
        for b in range(1, 32, 2):
            m = ordered_degree(a, b+1, a, b)//2
            if m%2 == 0:
                bounds[a, b] = m
    product = {key:1 for key in bounds}
    remaining = set(bounds)
    print("Classes",len(remaining),"max unordered degree",max(bounds.values()))
    if len(sys.argv)==1:
        with PATH.open() as f:
            rows = [tuple(map(int,r)) for r in csv.reader(f)]
        supplied = {tuple(r[:3]):r[3:] for r in rows}
        assert len(supplied)==len(rows)
    else:
        rows = []
    for n, tail in TAILS.items():
        if not remaining:
            break
        irreducible(n, tail)
        p = {9:3, 25:5, 27:3}.get(n,n)
        assert not any(p%i==0 for i in range(2,p))
        assert n in (p,p*p,p**3)
        M, r = 2**n-1, 2**((n+1)//2)
        cases = {}
        for a,b in sorted(remaining):
            if product[a,b]%p==0 or gcd(a+b*r,M)!=1:
                continue
            e = (a+(b+1)*r)*pow(a+b*r,-1,M)%M or M
            cases[n,a,b] = e
        if len(sys.argv)>1:
            jobs = ''.join(f"{n} {tail} {d}\n" for d in cases.values())
            result = run([sys.argv[1]], input=jobs,text=True,capture_output=True,check=True)
            found = [tuple(map(int,line.split(','))) for line in result.stdout.splitlines()]
            assert len(found)==len(cases)
            supplied = {key:row[1:] for key,row in zip(cases,found) if row[2]}
            rows.extend(key+val for key,val in supplied.items())
        for key,e in cases.items():
            if key not in supplied:
                continue
            d,x,y = supplied.pop(key)
            assert d == e
            verify(n,tail,d,x,y)
            _,a,b = key
            product[a,b] *= p
            if product[a,b] >= bounds[a,b]:
                remaining.remove((a,b))
        print(n,len(remaining),"remaining",flush=True)
    assert not remaining and not supplied
    if len(sys.argv)>1:
        with PATH.open('w') as f:
            csv.writer(f,lineterminator='\n').writerows(rows)
    print("Total witnesses",len(rows),sorted(Counter(r[0] for r in rows).items()))


if __name__=="__main__":
    main()
