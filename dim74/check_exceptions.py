"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import isqrt
from pathlib import Path

q=2**37
M=q-1
H=5331
c=107534244134


def mul(x,y):
    a=0
    while y:
        if y&1:
            a ^= x
        x <<= 1
        if x>=q:
            x ^= q+63
        y >>= 1
    return a


def power(x,j):
    a=1
    while j:
        if j&1:
            a=mul(a,x)
        x=mul(x,x)
        j >>= 1
    return a


def check_exceptions(path):
    assert H==3*1777 and (q+1)%H==0 and M==223*616318177
    for p in (3,1777,223,616318177):
        assert all(p%k for k in range(2,isqrt(p)+1))
    assert power(2,M)==1 and all(power(2,M//p)!=1 for p in (223,616318177))
    C=[0,c]
    for j in range(2,H+1):
        C.append(mul(c,C[-1])^C[-2])
    assert C[H]==0 and all(C[1:H])
    base=(2**18+3,2**18+2**9-1)
    exps={d for a in base for d in (a,pow(a,-1,M))}
    remaining={(d,t) for d in exps for t in range(3,H//2,3)}
    assert len(remaining)==3552
    for line in Path(path).read_text().splitlines():
        d,t,j,x=map(int,line.split(','))
        assert 0<j<H and 0<=x<q
        assert (d,t) in remaining
        value=power(x,d)^power(x^1,d)
        assert mul(value,power(C[j],d))==C[j*t%H]
        remaining.remove((d,t))
    assert not remaining
    print('Verified all 3,552 subgroup witnesses for the Welch and Niho rows and their inverses.')
    return exps


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    check_exceptions(Path(__file__).with_name('exceptions.csv'))
