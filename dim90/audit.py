"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu"""
from math import gcd, isqrt
from pathlib import Path

q=2**45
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
            x ^= q+27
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
    for p in [3,7,11,19,31,73,151,331,631,23311,18837001]:
        assert all(p%j for j in range(2,isqrt(p)+1))
    assert M==7*31*73*151*631*23311 and N==1867833*18837001
    assert power(2,M)==1
    assert all(power(2,M//p)!=1 for p in [7,31,73,151,631,23311])
    prod,exp=extension(c)
    u=(0,1)
    assert exp(u,N)==ONE
    assert all(exp(u,N//p)!=ONE for p in [3,11,19,331,18837001])
    assert exp(u,q)==(c,1)
    C=lambda j:add(exp(u,j),exp(u,(-j)%N))[0]
    assert C(1)==c
    for idx,(typ,k,e,r,t0) in enumerate(manifest):
        h=1867833
        step=C(h)
        for t in (r,h-r):
            prev= C(h-t)
            curr=C(t)
            for j in range(4):
                assert curr==C(t+j*h)
                prev,curr=curr,mul(curr,step)^prev
        for t in (t0,r+1867833):
            d=e+((e-t)*pow(2,-1,N)%N)*M
            assert d%M==e and d%N==t
            prev=curr=C(t)
            step=mul(curr,curr)
            for j in range(1,13,2):
                assert curr==C(j*t)
                prev,curr=curr,mul(curr,step)^prev
            j=2*idx+1
            den=C(j)
            x=prod(exp(u,j),(power(den,M-1),0))
            assert exp(x,q)==add(x,ONE) and x[1]
            value=add(exp(x,d),exp(add(x,ONE),d))
            assert value==(mul(C(j*t),power(den,M-e)),0)
            if typ==2:
                y=power(j,e)^power(j^1,e)
                assert member(y,k,45,mul)
            if t==t0:assert not inside(value[0],typ,k)
            assert inside(power(j,e)^power(j^1,e),typ,k)


def member(y,k,m,product):
    # Direct matrix multiplication, one factor at a time.
    if y==1:
        return True
    u=1^y
    a,b,c,d=1,0,0,1
    for _ in range(m):
        a,b,c,d=product(u,a^c),product(u,b^d),a,b
        for _ in range(k):
            u=product(u,u)
    assert product(a,d)^product(b,c)==1
    assert a^d in (0,1)
    return a==d and (a,b,c,d)!=(1,0,0,1)


def compare(m,tail):
    # Complete derivative images without using matrix formulas.
    order=2**m-1
    logs=[0]*(order+1)
    powers=[]
    x=1
    for i in range(order):
        logs[x]=i
        powers.append(x)
        x=(x<<1)^((x>>(m-1))*(order+1+tail))
        assert (x==1)==(i==order-1)
    def product(x,y):
        if not x or not y:
            return 0
        return powers[(logs[x]+logs[y])%order]
    for k in range(1,m):
        if gcd(k,m)>1:
            continue
        e=1-2**k+4**k
        image={1}
        for x in range(2,order,2):
            image.add(powers[e*logs[x]%order]^powers[e*logs[x+1]%order])
        assert image=={y for y in range(order+1) if member(y,k,m,product)}


def audit():
    for m,tail in [(3,3),(5,5),(7,3),(9,17)]:
        compare(m,tail)
    manifest=[tuple(map(int,line.split())) for line in Path('rows.txt').read_text().splitlines()]
    assert len(manifest)==24
    log=Path('lift90.txt').read_text().splitlines()
    def decode(line):
        return {k:int(v) for k,v in (w.split('=') for w in line.split())}
    assert len(log)==26
    a=decode(log[0])
    assert a==dict(q=q,c=3,period=1867833,P=18837001)
    fields(a['c'],manifest)
    total=0
    by_e={decode(line)['e']:decode(line) for line in log[1:-1]}
    for _,_,e,r,t in manifest:
        assert gcd(r,1867833)==3
        a=by_e[e]
        assert 0<a['max_hit']<256 and a['max_hit']%2
        assert a['survivors']==1 and a['expected']==t
        assert a['tested']==18837000
        total+=a['tested']
    assert total==452088000 and decode(log[-1])==dict(total=total)
    print('Checked row counts, memberships, small matrix tests and conjugate-pair samples.')

def inside(v,typ,k):
    if typ==1:return tr(v,45)==1
    if typ==2:return member(v,k,45,mul)
    assert typ==3 and k==9
    if v==1:return True
    coeff=[1]
    for _ in range(5):
        coeff=[p^mul(v,q) for p,q in zip(coeff+[0],[0]+coeff)]
        v=power(v,512)
    _,x,y,z,r,h=coeff
    assert all(power(a,512)==a for a in coeff)
    l=1^y^mul(x,z)^mul(z,z)
    c=1^y^mul(x,z)^mul(mul(x,x),r^mul(x,h))
    den=1^mul(mul(x,x),c)
    assert den
    u=mul(x,h)
    num=r^u^mul(u,u)^mul(l,c)
    return tr(mul(num,power(den,510)),9)==0

def tr(x,n):
    y=0
    for _ in range(n):
        y^=x
        x=mul(x,x)
    assert y in [0,1]
    return y

if __name__=='__main__':
    if not __debug__:raise ValueError('Run without -O')
    audit()
