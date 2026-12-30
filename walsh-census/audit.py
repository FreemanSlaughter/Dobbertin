# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""Verify the completed sieve outputs, weight exclusions and explicit collisions."""
from math import gcd
from pathlib import Path
from itertools import combinations
from targets import targets

def orbit_data(n):
    k=n//2
    M=2**n-1
    def rot(d):
        return min((d<<i)%M for i in range(n))
    def inv(d):return rot(pow(d,-1,M))
    def rep(d):return min(rot(d),inv(d))
    G=[1+2**i for i in range(k+1)]
    r=2**pow(4,-1,n)
    ratios={rep(g*pow(h,-1,M)) for g in G for h in G}
    isolated=set(map(rep,[2**k+3,1+r-r*r,13*pow(3,-1,M),1+(3<<(k-1)),1+r*r-r**3]))
    assert len(ratios)==k*(k+1)//2 and not ratios&isolated and len(isolated)==5
    expected=ratios|isolated
    return rot,inv,rep,expected|{inv(d) for d in expected}

def witnesses(n):
    for line in Path('exclusions.csv').read_text().splitlines()[1:]:
        m,d,j,x,v=map(int,line.split(','))
        if m!=n:continue
        M=2**n-1
        assert 0<j<M and x==(-d*j)%M
        assert v==j.bit_count()+x.bit_count()<=n//2
        yield d

def sieve(n):
    M=2**n-1
    rot,inv,rep,expected=orbit_data(n)
    src=Path(f'orig{n}.txt').read_text().splitlines()
    n0,words,one,both=map(int,src[0].split(','))
    def primitive(l):return 2**l-sum(primitive(a) for a in range(1,l) if not l%a)
    assert n0==n and words*n==primitive(n) and one>=both
    data=list(map(int,src[1:]))
    assert sorted(set(data))==data and len(data)==both
    for d in data:
        assert 0<d<M and gcd(d,M)==1 and rot(d)==d and inv(d) in data
    # Check even the periodic weight-three masks omitted by the upstream sieve.
    for w in range(1,5):
        masks=set()
        for p in combinations(range(1,n),w-1):
            j=1+sum(1<<i for i in p)
            if rot(j)==j:masks.add(j)
        for d in expected:
            assert all((d*j%M).bit_count()<=n//2+w for j in masks)
    extra=list(witnesses(n))
    assert len(set(extra))==len(extra)
    assert set(data)==expected|set(extra) and not expected.intersection(extra), (n,set(data)^expected)
    high=set(map(rep,expected))
    standard={rep(d) for j in range(1,n//2+1) if gcd(j,n)==1
              for d in [1+2**j,1-2**j+4**j]}
    standard.update((rep(2**(n//2)+3),rep(2**(n//2)+2**(-pow(4,-1,n)%n)-1)))
    assert standard<=high
    all_apn=standard|{rep(M-1)}
    if n%5==0:all_apn.add(rep(M//(2**(n//5)-1)-2))
    assert all_apn&high==standard
    print(n,one,both,len(extra),len(expected),len(high),len(standard),flush=True)

def mul(x,y):
    r=0
    while y:
        if y&1:r^=x
        x<<=1
        if x>>43:x^=(1<<43)+89
        y>>=1
    return r
def power(x,e):
    a=1
    while e:
        if e&1:a=mul(x,a)
        x=mul(x,x)
        e>>=1
    return a
def collisions():
    # 43 is prime. X^(2^43)=X and neither linear factor occurs.
    assert power(2,2**43)==2 and (89&1) and (89).bit_count()%2==0
    need=set(targets())
    for line in Path('collisions.csv').read_text().splitlines():
        d,x,y=map(int,line.split(','))
        assert 0<=x<2**43 and 0<=y<2**43 and x^y>1
        assert power(x,d)^power(x^1,d)==power(y,d)^power(y^1,d)
        need.remove(d)
    assert not need
    print('All 193 degree-43 collisions checked.')

if __name__=='__main__':
    if not __debug__:raise ValueError('Run without -O')
    print('degree one_side both_sides excluded high_rotations high_classes standard_AB_classes')
    for n in [41,43,45]:sieve(n)
    collisions()
