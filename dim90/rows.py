# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
from pathlib import Path
from math import gcd,lcm
import sys
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'coverage'))
from index import standard
if not __debug__:raise ValueError('Run with assertions')
M,N=2**45-1,2**45+1
A,B=2**15+1,2**9+1
D=gcd(A,B)
L=lcm(A,B)
P=N//L
assert L==1867833 and P==18837001 and L*P==N
assert all(P%i for i in range(2,4342))
S=standard(45)
T=standard(90)
U,V=standard(30),standard(18)
def orb(e):
    return min((e<<i)%M for i in range(45))
def residues(e):
    C={d%A for d in U if (d-e)%(A-2)==0}
    F={d%B for d in V if (d-e)%(B-2)==0}
    return {x+A*((y-x)//D*pow(A//D,-1,B//D)%(B//D)) for x in C for y in F if (x-y)%D==0}
rows=[(1,k,2**k+1) for k in range(1,23) if gcd(k,45)==1]
rows+=[(2,k,4**k-2**k+1) for k in range(2,23) if gcd(k,45)==1]
rows+=[(3,9,M//511-2)]
assert {orb(e) for _,_,e in rows}=={e for e in map(orb,S) if residues(e)}
assert len({orb(e) for _,_,e in rows})==len(rows)==24 and len(T)==2160
covered=set()
for typ,k,e in rows:
    r,s=sorted(residues(e))
    assert r+s==L and gcd(r,L)==3
    roots={d%N for d in T if d%M==e}
    assert len(roots)==2 and {d%L for d in roots}=={r,s}
    t,=[d for d in roots if d%L==r]
    assert N-t in roots and gcd(t,N)==3
    for y in roots:
        d=e+M*((y-e)*pow(M,-1,N)%N)
        covered.update((d<<i)%(M*N) for i in range(45))
    print(typ,k,e,r,t)
assert covered==T
