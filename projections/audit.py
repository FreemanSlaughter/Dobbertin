"""Check input fields, subgroup orders, projected rows and standard sets.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from pathlib import Path
from fields import parameters, mod

BASES=(32,34,36,38,42,46,48,54,62,66,78)


def standard(n):
    M=(1<<n)-1
    powers=set()
    for i in range(1,n):
        if gcd(i,n)==1:
            a=1<<i
            for e in (a+1,a*a-a+1):
                powers.update(e*(1<<j)%M for j in range(n))
    return powers


def check_order(m,tail,factors,c):
    q=1<<m
    N=q+1
    assert 1<=c<q and tail<256
    def mul(a,b):
        z=0
        while b:
            z ^= (b&1)*a
            a <<= 1
            b >>= 1
        return mod(z,q+tail)
    # In the two-dimensional algebra defined by u^2=c*u+1.
    def product(x,y):
        a,b=x
        f,g=y
        t=mul(b,g)
        return mul(a,f)^t,mul(a,g)^mul(b,f)^mul(t,c)
    def power(j):
        a=(1,0)
        u=(0,1)
        while j:
            if j&1:
                a=product(a,u)
            u=product(u,u)
            j>>=1
        return a
    assert power(q)==(c,1) and power(N)==(1,0)
    for h in factors:
        p=next(i for i in range(2,h+1) if h%i==0)
        assert power(N//p)!=(1,0)


def verify(m,tail,factors,lines):
    q=1<<m
    M=q-1
    N=q+1
    assert parameters(m)==[m,tail]+factors
    lesser=set()
    greater=set()
    nr=ns=nextra=0
    for gold in (True,False):
        a,b,c=next(lines).split()
        assert a==f'm={m}' and b==f'tail={tail}' and c.startswith('generator=')
        check_order(m,tail,factors,int(c.split('=')[1]))
        for k in range(1 if gold else 3,m//2,2):
            if gcd(k,m)!=1:
                continue
            nr+=1
            s=1<<k
            e=s+1 if gold else s*s-s+1
            row={e*(1<<j)%M for j in range(m)}
            assert len(row)==m and not row & lesser
            lesser |= row
            header,values=next(lines).split(" : ")
            name,*data=header.split()
            assert name==f'k={k}' and len(data)==len(factors)
            n=0
            for step,h in zip(data,reversed(factors)):
                hh,r,l=map(int,step.split('/'))
                assert hh==h and 0<r<=h//2
                assert (l==r if n==0 else 0<l<=2*n*r)
                n=l
            values=list(map(int,values.split()))
            assert len(values)==n
            expected=({1,s,s-1,s+1} | ({7} if k==1 else set()) if gold
                      else {s*s-s+1,s*s+s+1})
            assert values==sorted(expected)
            ns+=n
            for t in values:
                d=e+M*((e-t)*pow(2,-1,N)%N)
                assert 0<t<=N//2 and d%N==t and d%M==e and gcd(d,M*N)==3
                if gold and (t==s or (t==1 and k>1)):
                    j=k+1 if t==s else m-k+1
                    assert 0<j<m
                    assert (d*(2 if t==s else 1<<j))%(M*N)==q+1+(1<<j)
                    nextra+=1
                    continue
                lifts={d*(1<<i)%(M*N) for i in range(2*m)}
                assert len(lifts)==2*m and not lifts & greater
                greater |= lifts
    assert lesser==standard(m) and greater==standard(2*m)
    print(m,2*m,nr,ns,nextra,len(greater)//(2*m),len(greater))
    return nr,ns,nextra,len(greater)//(2*m),len(greater)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    params=[list(map(int,row.split())) for row in Path('fields.txt').read_text().splitlines()]
    assert tuple(row[0] for row in params)==BASES
    lines=iter(Path('census.log').read_text().splitlines())
    print("base dimension restrictions projected excluded classes exponents")
    results=[verify(m,tail,factors,lines) for m,tail,*factors in params]
    assert next(lines,None) is None
    print("total",*map(sum,zip(*results)))
