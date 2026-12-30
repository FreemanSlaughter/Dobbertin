"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd, isqrt
from pathlib import Path
from rows import orbit, rows, standard

q=2**35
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
            x ^= q+5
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
    for p in [3,11,31,43,71,127,281,86171,122921]:
        assert all(p%j for j in range(2,isqrt(p)+1))
    assert M==31*71*127*122921 and N==1419*281*86171
    assert power(2,M)==1
    assert all(power(2,M//p)!=1 for p in [31,71,127,122921])
    prod,exp=extension(c)
    u=(0,1)
    assert exp(u,N)==ONE
    assert all(exp(u,N//p)!=ONE for p in [3,11,43,281,86171])
    assert exp(u,q)==(c,1)
    C=lambda j:add(exp(u,j),exp(u,(-j)%N))[0]
    assert C(1)==c
    for idx,(_,_,e,r,s,t0) in enumerate(manifest):
        for t in (t0 or r,s+1419):
            d=e+((e-t)*pow(2,-1,N)%N)*M
            assert d%M==e and d%N==t
            for stride in (1,281):
                prev=curr=C(stride*t)
                step=mul(curr,curr)
                for j in range(1,13,2):
                    assert curr==C(stride*j*t)
                    prev,curr=curr,mul(curr,step)^prev
                j=(2*idx+1)*stride
                den=C(j)
                x=prod(exp(u,j),(power(den,M-1),0))
                assert exp(x,q)==add(x,ONE) and x[1]
                value=add(exp(x,d),exp(add(x,ONE),d))
                assert value==(mul(C(j*t),power(den,M-e)),0)


def small(n,tail):
    m=2**n-1
    powers=[1]*m
    logs=[0]*(m+1)
    x=1
    for i in range(m):
        powers[i]=x
        logs[x]=i
        x=(x<<1)^((x>>(n-1))*(m+1+tail))
        assert (x==1)==(i==m-1)
    good=set()
    for d in range(1,m):
        if d!=min(orbit(d,n)):
            continue
        seen={1}
        for x in range(2,m,2):
            y=powers[(d*logs[x])%m]^powers[(d*logs[x+1])%m]
            if y in seen:
                break
            seen.add(y)
        else:
            good.update(orbit(d,n))
    assert good==standard(n)
    print('degree',n,'count',len(good))


def audit():
    small(10,9)
    small(14,43)
    assert len(standard(35))==1855 and len(standard(70))==1680
    manifest=list(rows())
    assert len(manifest)==25
    assert manifest==[tuple(map(int,line.split())) for line in Path('rows.txt').read_text().splitlines()]
    log=Path('lift70.log').read_text().splitlines()
    def decode(tokens):
        return {k:int(v) for k,v in (w.split('=') for w in tokens)}
    assert len(log)==26
    a=decode(log[0].split())
    H=N//281
    assert a['q']==q and a['period']==1419 and a['H']==H
    fields(a['c'],manifest)
    before=after=0
    for (_,_,e,r,s,t),line in zip(manifest,log[1:]):
        assert gcd(r,1419)==gcd(s,1419)==3
        tokens=line.split()
        a=decode(tokens[:6])
        assert a['e']==e and 0<a['small_j']<65536 and a['small_j']%2
        assert a['small_left']==int(t!=0)
        assert a['full_tests']==280*a['small_left']
        assert a['left']==int(t!=0)
        assert list(map(int,tokens[6:]))==([t] if t else [])
        assert (t==0 and a['full_j']==0) or (0<a['full_j']<65536 and a['full_j']%2)
        before+=2*(86171-1)*(281-1)
        after+=a['full_tests']
    assert (before,after)==(1206380000,6720)
    print('Checked row counts, standard classes and conjugate-pair samples.')


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run without -O')
    audit()
