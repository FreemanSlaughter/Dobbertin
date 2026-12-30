"""Inventory of unrestricted finite classifications, indexed by degree.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The proof sources establish exhaustiveness. This script checks the index,
builds the standard sets and counts them with duplicate exponents removed.
"""
import csv
import sys
from collections import Counter
from math import gcd
from pathlib import Path

ROOT=Path(__file__).resolve().parent.parent
EARLIER=set(range(3,35))|{36,38,40,42}
REPORT=set(range(44,61,2))
BASES=(32,34,36,38,42,46,48,54,62,66,78)
EXT={2*m:m for m in BASES}
DOBBERTIN={100:50,140:70}
WIDE={2*m:m for m in (40,44,52,58,60,74)}
DIRECT={31,35,37,39,41,45,62,66,70,74,78,90,180}


def source(n):
    if n in DIRECT:
        return f'dim{n}'
    if n in WIDE:
        return 'wide-lifts'
    if n in DOBBERTIN:
        return 'dobbertin-lifts'
    if n in EXT:
        return 'projections'
    if n in (29,58):
        return 'report-II/degree58'
    if n==33:
        return 'dim66'
    if n<=8 or 16<=n<=21 or (n%2==0 and 32<=n<=42):
        return 'projection-bases'
    assert n in REPORT or 9<=n<=15 or 22<=n<=28 or n==30
    return 'report-II/all'


def closure(n,exponents):
    M=(1<<n)-1
    reps={d%M for d in exponents}
    if n%2:
        reps |= {pow(d,-1,M) for d in reps}
    powers={d*(1<<i)%M for d in reps for i in range(n)}
    assert all(gcd(d,M)==(1 if n%2 else 3) for d in powers)
    return powers


def standard(n):
    M=(1<<n)-1
    reps=set()
    for i in range(1,n):
        if gcd(i,n)==1:
            s=1<<i
            reps.update((s+1,s*s-s+1))
    if n%2:
        h=1<<(n//2)
        reps.update((h+3,h+(1<<(-pow(4,-1,n)%n))-1,M-1))
    if n%5==0:
        reps.add(M//((1<<(n//5))-1)-2)
    return closure(n,reps)


def inventory():
    degrees=EARLIER|REPORT|EXT.keys()|DOBBERTIN.keys()|WIDE.keys()|DIRECT
    assert degrees==set(range(3,43))|set(range(44,81,2))|{45,84,88,90,92,96,100,104,108,116,120,124,132,140,148,156,180}
    assert (len(EARLIER),len(REPORT),len(degrees))==(36,9,76)
    sub={**EXT,**DOBBERTIN,**WIDE,62:31,66:33,70:35,74:37,78:39,90:45,180:90}
    projected={}
    for line in (ROOT/'projections/counts.txt').read_text().splitlines()[1:-1]:
        m,n,_,_,_,classes,size=map(int,line.split())
        assert EXT[n]==m
        projected[n]=(classes,size)
    assert projected.keys()==EXT.keys()
    dob={}
    for line in (ROOT/'dobbertin-lifts/audit.txt').read_text().splitlines():
        if not line.startswith('counts ') or not line.split()[1].isdigit():
            continue
        m,n,_,_,_,classes,size=map(int,line.split()[1:])
        if n in DOBBERTIN:
            assert DOBBERTIN[n]==m
            dob[n]=(classes,size)
    assert dob.keys()==DOBBERTIN.keys()
    projected.update(dob)
    wide={}
    for line in (ROOT/'wide-lifts/counts.txt').read_text().splitlines()[1:]:
        m,n,_,_,_,classes,size=map(int,line.split())
        assert WIDE[n]==m
        wide[n]=(classes,size)
    assert wide.keys()==WIDE.keys()
    assert tuple(map(sum,zip(*wide.values())))==(276,31608)
    projected.update(wide)
    rows90=(ROOT/'dim90/lift90.txt').read_text().splitlines()
    assert len(rows90)==26 and rows90[-1]=='total=452088000'
    assert all('tested=18837000 ' in line and ' survivors=1 ' in line for line in rows90[1:-1])
    projected[90]=(24,2160)
    for name in ('audit.txt','fast-audit.txt'):
        assert (ROOT/'dim180'/name).read_text().splitlines()[:2]==[
            'base classes 24 powers 2160', 'lift classes 48 powers 8640']
    projected[180]=(48,8640)
    counts=Counter()
    for n in sorted(degrees):
        folder=ROOT/source(n)
        assert (folder/'README.md').is_file(),n
        M=(1<<n)-1
        powers=standard(n)
        canonical=lambda d:min((d<<i)%M for i in range(n))
        rotations={canonical(d) for d in powers}
        classes=rotations if n%2==0 else {min(d,canonical(pow(d,-1,M))) for d in rotations}
        if n in (35,37,39,41,45):
            survivors=map(int,(folder/'survivors.txt').read_text().split())
            assert closure(n,survivors)==powers
        if n in projected:
            assert projected[n]==(len(rotations),len(powers))
        if n in sub:
            assert sub[n] in degrees and sub[n]*2==n
            assert {d%((1<<sub[n])-1) for d in powers} <= standard(sub[n])
        stage='earlier' if n in EARLIER else 'Report II' if n in REPORT else 'subsequent'
        counts[stage]+=len(rotations)
        yield (n,stage,sub.get(n,''),len(powers),len(rotations),len(classes),source(n))
    assert counts['Report II']==181


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    output=csv.writer(sys.stdout,lineterminator='\n')
    output.writerow(['dimension','stage','base_input','exponents','rotation_classes',
                     'classes_with_inversion_when_defined','source_directory'])
    output.writerows(inventory())
