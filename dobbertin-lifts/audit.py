"""Check input fields, subgroup orders, projected rows and standard sets.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd, isqrt
from pathlib import Path
from fields import parameters, mod

BASES=(40,50,70)


def standard(n):
    assert n%10==0
    M=(1<<n)-1
    powers=set()
    for i in range(1,n):
        if gcd(i,n)==1:
            a=1<<i
            for e in (a+1,a*a-a+1):
                powers.update(e*(1<<j)%M for j in range(n))
    e=M//((1<<(n//5))-1)-2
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
        p=next((i for i in range(2,isqrt(h)+1) if h%i==0),h)
        assert power(N//p)!=(1,0)


def verify(m):
    q=1<<m
    M=q-1
    N=q+1
    _,tail,*factors=parameters(m)
    assert tail<64
    assert all(h < 1<<32 for h in factors)
    assert all(h < 1<<31 for h in factors[:-1])
    print("field",m,tail,*factors)
    lines=iter(Path(f'{m}.txt').read_text().splitlines())
    gold=iter(Path('gold40.txt').read_text().splitlines() if m==40 else [])
    lesser=set()
    greater=set()
    nr=ns=nextra=0
    for mode in ('GD' if m==40 else 'KGD'):
        threshold = mode=='G' and m==40
        if not threshold:
            a,b,c=next(lines).split()
            assert a==f'm={m}' and b==f'tail={tail}' and c.startswith('generator=')
            check_order(m,tail,factors,int(c.split('=')[1]))
        for k in range(3 if mode=='K' else 1,m//2,2):
            if gcd(k,m)!=1:
                continue
            nr+=1
            s=1<<k
            if mode=='K':
                e=s*s-s+1
                expected={e,s*s+s+1}
            elif mode=='G':
                e=s+1
                expected={1,s,s-1,s+1} | ({7} if k==1 else set())
            else:
                e=M//((1<<(m//5))-1)-2
                t=(M*N//((1<<(2*m//5))-1)-2)%N
                expected={min(t,N-t)}
            row={e*(1<<j)%M for j in range(m)}
            assert len(row)==m and not row & lesser
            lesser |= row
            header,values=next(gold if threshold else lines).split(" : ")
            name,*data=header.split()
            assert name==f'{mode}{k}'
            if threshold:
                assert not data
                n=4
            else:
                assert len(data)==len(factors)
                n=0
                for step,h in zip(data,reversed(factors)):
                    hh,r,l=map(int,step.split('/'))
                    assert hh==h and 0<r<=h//2
                    assert (l==r if n==0 else 0<l<=2*n*r)
                    n=l
            values=list(map(int,values.split()))
            assert len(values)==n and values==sorted(expected)
            ns+=n
            for t in values:
                d=e+M*((e-t)*pow(2,-1,N)%N)
                assert 0<t<=N//2 and d%N==t and d%M==e and gcd(d,M*N)==3
                if mode=='G' and (t==s or (t==1 and k>1)):
                    j=k+1 if t==s else m-k+1
                    assert 0<j<m
                    assert (d*(2 if t==s else 1<<j))%(M*N)==q+1+(1<<j)
                    nextra+=1
                    continue
                lifts={d*(1<<i)%(M*N) for i in range(2*m)}
                assert len(lifts)==2*m and not lifts & greater
                greater |= lifts
            if mode=='D':
                break
    assert next(lines,None) is None and next(gold,None) is None
    assert lesser<=standard(m)
    # At m=40 this counts only the Gold and Dobbertin restriction rows.
    assert greater=={x for x in standard(2*m) if x%M in lesser}
    if m!=40:
        assert lesser==standard(m)
    else:
        assert len(lesser)==9*m and len(standard(m))==16*m
    result=(nr,ns,nextra,len(greater)//(2*m),len(greater))
    print("counts",m,2*m,*result)
    return result


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    print("counts base dimension restrictions projected excluded classes exponents")
    results=[verify(m) for m in BASES]
    print("total",*map(sum,zip(*results)))
