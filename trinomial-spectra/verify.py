"""Audit index coverage, histograms, and two independent earlier sets of counts."""
from pathlib import Path
import ast
import csv
from math import comb

if not __debug__:
    raise SystemExit("Use Python assertions")
root = Path(__file__).resolve().parent
primes = (7,11,13,17,19,23,29,31)


def table(name):
    with (root/name).open() as f:
        for row in list(csv.reader(f))[1:]:
            yield tuple(map(int,row))


def orbit(t,n):
    s = {t,pow(t,-1,n),pow(1-t,-1,n)}
    return s | {(1-u)%n for u in s}


def totals(freq):
    return (1+sum(freq.values()),
            sum(4*r*(r-1)*k for r,k in freq.items()),
            sum(8*r*(r-1)*(r-3)*k for r,k in freq.items()))


def audit():
    raw = list(table('spectra.csv'))
    data = {}
    for n,p,b,t,a,*values in raw:
        assert n in primes and 1<=a<=n//2 and 3<=t<n
        assert t==min(orbit(t,n)) and len(values)==8
        assert all(k>=0 and k%n==0 for k in values)
        freq = {2**(j+1)-1:k for j,k in enumerate(values)}
        assert sum(r*k for r,k in freq.items())==2**(n-1)-1
        assert not any(r>=2**(t-1) and k for r,k in freq.items())
        data[n,t,a] = freq
    expected = {(n,t,a) for n in primes for t in range(3,n)
                if t==min(orbit(t,n)) for a in range(1,n//2+1)}
    assert len(raw)==len(expected) and set(data)==expected
    for n,t,a in sorted(data):
        assert data[n,t,a]==data[n,t,1], (n,t,a)
    print(len(raw),"computed histograms agree within each normalized support class")

    earlier = {(n,t):rank for n,t,rank in table('runs.csv')}
    triples = 0
    for n in primes:
        covered = set()
        for a in range(1,n):
            for t in range(2,n):
                T = min(orbit(t,n))
                for j in range(n):
                    covered.add(tuple(sorted((j,(j+a)%n,(j+a*t)%n))))
                if T==2:
                    W=2**(n-1)
                else:
                    W=totals(data[n,T,1])[0]
                if n>=11 and t<=n//2:
                    assert earlier[n,t]==W
        assert len(covered)==comb(n,3)
        triples += len(covered)
    print(triples,"unordered three-element supports covered, including progressions")
    print("Run ranks agree with Report IV")

    old = {}
    for line in (root/'results.log').read_text().splitlines():
        n,record = line.split(' ',1)
        old[int(n)]=ast.literal_eval(record)
    g = list(table('generators.csv'))
    assert [(r[0],r[3]) for r in g]==[(n,a) for n in primes for a in range(1,n//2+1)]
    for n,p,b,a,i,j,k,W,T2,T3 in g:
        assert (1+i+j+k,24*j+168*k,1344*k)==(W,T2,T3)
        assert W==2**(n-1)-T2//12+T3//168
        if n in old:
            assert (W,T2,T3)==old[n]
        t = min(orbit(4,n))
        if t==2:
            assert W==2**(n-1) and T2==T3==0
        else:
            assert (W,T2,T3)==totals(data[n,t,1])
        if a==1:
            print("width four",n,W,T2,T3)


if __name__=='__main__':
    audit()
