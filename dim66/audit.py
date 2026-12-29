"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd, isqrt
from pathlib import Path
from rows import orbit, rows, standard

q=2**33
M=q-1
N=q+1
ONE=(1,0)


def mul(x,y):
    a=0
    while y:
        if y&1:
            a ^= x
        x <<= 1
        if x>=q:
            x ^= q+83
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


def add(x,y):
    return x[0]^y[0],x[1]^y[1]


def extension(c):
    # Coordinates with u^2=c*u+1.
    def product(x,y):
        a,b=x
        r,s=y
        z=mul(b,s)
        return mul(a,r)^z,mul(a,s)^mul(b,r)^mul(c,z)

    def exp(x,j):
        a=ONE
        while j:
            if j&1:
                a=product(a,x)
            x=product(x,x)
            j >>= 1
        return a

    return product,exp


def fields(c, manifest):
    for p in [3,7,23,67,89,683,20857,599479]:
        assert all(p%j for j in range(2,isqrt(p)+1))
    assert M==7*23*89*599479 and N==9*67*683*20857
    assert power(2,M)==1
    assert all(power(2,M//p)!=1 for p in [7,23,89,599479])
    prod,exp=extension(c)
    u=(0,1)
    assert exp(u,N)==ONE
    assert all(exp(u,N//p)!=ONE for p in [3,67,683,20857])
    assert exp(u,q)==(c,1)
    C=lambda j:add(exp(u,j),exp(u,(-j)%N))[0]
    assert C(1)==c
    for idx,(_,_,e,r,s,t0) in enumerate(manifest):
        for h in (r,s):
            a,b=C(6147-h),C(h)
            for k in range(4):
                assert b==C(h+6147*k)
                a,b=b,a^mul(C(6147),b)
        for t in (t0,s+6147):
            j=2*idx+1
            d=e+((e-t)*pow(2,-1,N)%N)*M
            assert d%M==e and d%N==t
            den=C(j)
            x=prod(exp(u,j),(power(den,M-1),0))
            assert exp(x,q)==add(x,ONE) and x[1]
            value=add(exp(x,d),exp(add(x,ONE),d))
            assert value==(mul(C(j*t%N),power(den,M-e)),0)


def audit():
    base=Path('base33.log').read_text().splitlines()
    ds=[int(line.split()[1]) for line in base[:-1]]
    assert len(ds)==len(set(ds))==22
    S=set()
    for d in ds:
        S.update(orbit(d,33))
        S.update(orbit(pow(d,-1,M),33))
    assert S==standard(33) and len(S)==1419
    assert base[-1]=='rows 27250 lifts 253 checked 6894250 first 6893465 extra 763 survivors 22 rotations 43'
    assert 27250==(3*(599479-1)//33+2)//2
    assert len(standard(11))==253 and len(standard(3))==3
    for line in Path('small.log').read_text().splitlines():
        a=line.split()
        n=int(a[1])
        assert int(a[3])==len(standard(n))
        assert {int(v) for v in a[5:]}=={min(orbit(d,n)) for d in standard(n)}
    manifest=list(rows())
    assert len(manifest)==19 and len(standard(66))==1254
    assert manifest==[tuple(map(int,line.split())) for line in Path('rows.txt').read_text().splitlines()]
    log=Path('lift66.log').read_text().splitlines()
    def decode(line):
        return {k:int(v) for k,v in (w.split('=') for w in line.split())}
    assert len(log)==21
    a=decode(log[0])
    assert a['q']==q and a['period']==6147
    fields(a['c'],manifest)
    for (_,_,e,r,s,t),line in zip(manifest,log[1:-1]):
        assert gcd(r,6147)==gcd(s,6147)==3
        a=decode(line)
        assert a['e']==e and a['t']==t and 0<a['probes']<=4096
        assert a['total']==2*(N//6147)
        assert a['gcd']==a['total']-2*66*20856
    assert decode(log[-1])==dict(total=53101922,gcd=795074,derivative=52306829,survivors=19)
    print('Checked smaller-field lists, lift counts, standard classes and conjugate-pair samples.')


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    audit()
