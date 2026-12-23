"""Audit exact scan domains, recorded ranks and internal checks.
Run scan.cpp and quotient.cpp to recompute the ranks themselves.
"""
import csv
from itertools import combinations, product
from math import gcd
from pathlib import Path
from collections import defaultdict
from candidates import candidates
import sys

def read(file):
    out = defaultdict(dict)
    with Path(file).open() as f:
        for row in csv.DictReader(f):
            n,d,r = map(int, row.values())
            assert d not in out[n]
            assert 0 <= r <= 2**(n-1) and r%2==0
            assert r%n in (0,1,2)
            out[n][d]=r
    return dict(out)

def least(d,n):
    m=2**n-1
    return min((d*2**i-1)%m+1 for i in range(n))

def nonunit_set(n):
    m=2**n-1
    # All residues, independent of the known factors of M.
    return {least(d,n) for d in range(1,m+1) if gcd(d,m)>1}

def audit_nonunits():
    rows=read('nonunits.csv')
    assert set(rows)=={11,23}
    for n,R in rows.items():
        assert set(R)==nonunit_set(n)
        m=2**n-1
        assert R[m]==2
        print('nonunits',n,len(R),max((r,d) for d,r in R.items()))
        for g in sorted({gcd(d,m) for d in R}):
            k=m//g
            cls=[(r,d) for d,r in R.items() if gcd(d,m)==g]
            assert all(r<=2+k*(k-1)//2 for r,d in cls)
            print(' gcd',g,len(cls),max(cls))

def reconstruct(n):
    m=2**n-1
    groups=defaultdict(set)
    def put(x,group):
        if gcd(m,x)==1:
            key=min(least(x,n),least(pow(x,-1,m),n))
            groups[key].add(group)
    for j in range(1,n):put(2**j-1,'run')
    for j,k in combinations(range(1,n),2):
        put(1+2**j+2**k,'weight3')
        for a,b,c in product((-1,1),repeat=3):
            put(a+b*2**j+c*2**k,'signed3')
    for j,k,l in combinations(range(1,n),3):
        put(1+2**j+2**k+2**l,'weight4')
    for i,j in product(range(1,n),repeat=2):
        for a,b,c in product((-1,1),repeat=3):
            put(a*(2**i+b)*pow(2**j+c,-1,m),'ratio')
    return dict(groups)

def standard29():
    n=29
    m=(1<<n)-1
    standard=set()
    def add(d):
        standard.add(min(least(d,n),least(pow(d,-1,m),n)))
    for i in range(1,n):
        add(2**i+1)
        add(2**(2*i)-2**i+1)
    add(2**14+3)
    add(2**14+2**7-1)
    add(-1)
    return standard

def audit_units():
    n=29
    rows=read('units29.csv')
    assert set(rows)=={n}
    R=rows[n]
    groups=reconstruct(n)
    assert groups==candidates(n)
    assert set(R)==set(groups)
    assert len(R)==2144
    assert all(r%n in (0,1) for r in R.values())
    full=standard29()
    assert {d for d,r in R.items() if r==2**28}==full
    # Published run ranks for lengths 1 through 14 from the third report.
    reference=[0,268435456,223686136,226881240,226830084,226830084,226830084,
               226881240,226776608,223686136,226881240,226776608,226776608,223686136]
    m=2**n-1
    for j in range(1,n):
        d=2**j-1
        k=min(least(d,n),least(pow(d,-1,m),n))
        r=2**28 if j==15 else reference[min(j,30-j)-1]
        assert R[k]==r
    print('all units tested',len(R),'standard',len(full))
    for tag in ('run','weight3','signed3','weight4','ratio','all'):
        S=[d for d in groups if tag=='all' or tag in groups[d]]
        W=[(R[d],d) for d in S if d not in full and ('run' not in groups[d] or tag=='run')]
        print(tag,len(S),'standard',len(set(S)&full),'nonstandard after run filter',len(W),
              'largest',max(W),'multiplicity',sum(r==top for top in [max(W)[0]] for r,d in W))
    print('top 10 nonstandard nonruns',sorted(W,reverse=True)[:10])

def audit_negative():
    rows=read('negative.csv')
    assert set(rows)=={7,11,13,17,19,23,29,31}
    for n in range(2,32):
        if n not in rows:
            continue
        # Kloosterman sum k_n satisfies k_0=-2, k_1=1.
        x,y=-2,1
        for i in range(2,n+1):
            x,y=y,-y-2*x
        q=1<<n
        run=q//2-(q+1-3*y)//12
        assert set(rows[n])==({2,3,4} if n<=23 else {4})
        for i,r in rows[n].items():
            assert r<=run
            assert (r==run)==(n==7 and i in (3,4))
        print('negative',n,rows[n],'run3',run)

if __name__=='__main__':
    if sys.argv[1:]==['nonunits']:
        for n in (11,23):
            for d in sorted(nonunit_set(n)):
                print(n,d)
    else:
        audit_negative()
        audit_nonunits()
        audit_units()
