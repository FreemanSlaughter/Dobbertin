"""Check coverage, standard residues, field identities and sample derivatives.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd, isqrt
from pathlib import Path
import sys

q=2**31
M=q-1
N=q+1
H=(N//3)//2
ONE=(1,0)


def rotate(d,n):
    return min((d<<i)%((1<<n)-1) for i in range(n))


def standard(n):
    exponents=set()
    for i in range(1,n):
        if gcd(i,n)==1:
            exponents.add(1+(1<<i))
            exponents.add(1+(1<<(2*i))-(1<<i))
    if n==31:
        exponents.update({2**15+3,2**15+2**23-1,M-1})
        exponents.update({pow(a,-1,M) for a in exponents})
    else:
        assert n==62
    return {rotate(d,n) for d in exponents}


def rows():
    base=standard(31)
    gold={rotate(1+(1<<i),31) for i in range(1,31)}
    inverse_gold={rotate(pow(d,-1,M),31) for d in gold}
    extra=base-gold-inverse_gold-{rotate(M-1,31)}
    assert (len(base),len(gold),len(inverse_gold),len(extra))==(63,15,15,32)
    positive=standard(62)
    assert len(positive)==29
    assert len({(d<<j)%(q*q-1) for d in positive for j in range(62)})==1798
    expected={e:set() for e in extra}
    for d in positive:
        e=rotate(d,31)
        if e in gold:
            assert d.bit_count()==2
            continue
        assert e in extra
        lifts={(d<<j)%(q*q-1) for j in range(62) if (d<<j)%M==e}
        assert len(lifts)==2
        t=min(x%N for x in lifts)
        assert t%3==0 and 1<=t//3<=H
        expected[e].add(t)
    assert sum(map(len,expected.values()))==14
    return sorted(expected.items())


def mul(x,y):
    a=0
    while y:
        if y&1:
            a^=x
        y>>=1
        x<<=1
        if x>=q:
            x^=q+9
    return a


def power(x,k):
    a=1
    while k:
        if k&1:
            a=mul(a,x)
        x=mul(x,x)
        k>>=1
    return a


def fields():
    for p in [M,N//3]:
        assert all(p%j for j in range(2,isqrt(p)+1))
    assert N==3*715827883 and power(2,M)==1
    # gamma^2 = c*gamma+1.
    c=24
    gamma=(0,1)

    def add(x,y):
        return x[0]^y[0],x[1]^y[1]

    def prod(x,y):
        a,b=x
        u,v=y
        z=mul(b,v)
        return mul(a,u)^z,mul(a,v)^mul(b,u)^mul(c,z)

    def exp(x,k):
        a=ONE
        while k:
            if k&1:
                a=prod(a,x)
            x=prod(x,x)
            k>>=1
        return a

    def C(j):
        z=add(exp(gamma,j%N),exp(gamma,(-j)%N))
        assert not z[1]
        return z[0]

    assert exp(gamma,N)==ONE and exp(gamma,q)==(c,1)
    assert C(3) and C(N//3)
    for idx,(e,standard_t) in enumerate(rows(),1):
        for t in [3*(idx**5%H+1),*standard_t]:
            j=10*idx-1
            d=e+((e-t)*pow(2,-1,N)%N)*M
            assert d%M==e and d%N==t
            den=C(j)
            x=prod(exp(gamma,j),(power(den,M-1),0))
            assert exp(x,q)==add(x,ONE) and x[1]
            b=add(exp(x,d),exp(add(x,ONE),d))
            assert b==(mul(C(j*t),power(den,M-e)),0)
            v=w=C(t)
            square=mul(v,v)
            for _ in range(j//2):
                v,w=w,mul(w,square)^v
            assert w==C(j*t)


def audit(path):
    lines=Path(path).read_text().splitlines()
    expected=rows()
    assert len(lines)==len(expected)
    total=0
    for (e,residues),line in zip(expected,lines):
        pieces=line.split()
        fields={p.split('=')[0]:int(p.split('=')[1]) for p in pieces[:7]}
        assert fields['e']==e and fields['cap']==2**27 and fields['bits']==4
        assert fields['domain']==H and 1<=fields['depth']<=160
        assert H<=fields['tested']<=H*fields['depth']
        assert fields['left']==len(pieces)-7
        assert list(map(int,pieces[7:]))==sorted(residues), (e,residues,line)
        total+=fields['tested']
    print('rows',len(lines),'lifts',len(lines)*H,'tests',total,'standard lifts',14)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    fields()
    print('Validated field identities, 31-bit restrictions and direct derivative samples.')
    if len(sys.argv)==1:
        audit('lift62.log')
    elif sys.argv[1]!='--sample':
        audit(sys.argv[1])
