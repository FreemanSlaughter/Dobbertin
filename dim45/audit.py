# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
from math import gcd,prod,isqrt

M=2**45-1
K=23310
O={pow(3,i,23311):i for i in range(K)}
T={(pow(362,i,631)<<j)%631:(i,j) for i in range(14) for j in range(45)}
assert set(T)==set(range(1,631))
assert set(O)==set(range(1,23311))
assert pow(362,14,631)==pow(3,K,23311)==pow(2,45,631)==1
ps=[631,23311,32767,73]
assert prod(ps)==M
crt=[(M//p)*pow(M//p,-1,p) for p in ps]
def rowinv(row):
    i,k=divmod(row,K)
    return (-i%14)*K+(-k%K)
def expand(row,e,c):
    assert 0<=row<14*K and row<=rowinv(row)
    assert 0<e<32767 and 0<c<73
    i,k=divmod(row,K)
    x=[pow(362,i,631),pow(3,k,23311),e,c]
    d=sum(a*b for a,b in zip(x,crt))%M
    assert gcd(d,M)==1 and [d%p for p in ps]==x
    return d
def normalized(d):
    i,j=T[d%631]
    d=d*pow(2,-j,M)%M
    row=i*K+O[d%23311]
    if row>rowinv(row):
        row=rowinv(row)
        d=pow(d,-1,M)
    assert expand(row,d%32767,d%73)==d
    return row,d%32767,d%73
def families():
    # Enumerate the odd-dimensional APN power families and both symmetries.
    B={M-1,2**22+3,2**22+2**11-1,M//511-2}
    for k in range(1,45):
        if gcd(k,45)==1:
            B.update((2**k+1,4**k-2**k+1))
    C={(v<<j)%M for x in B for v in (x,pow(x,-1,M)) for j in range(45)}
    assert len(C)==2385
    return C

def mul(x,y):
    z=0
    while y:
        if y&1:z^=x
        y>>=1
        x<<=1
        if x>M:x^=M+1+27
    return z
def power(x,d):
    z=1
    while d:
        if d&1:z=mul(z,x)
        d>>=1
        x=mul(x,x)
    return z
def rot(x):return min((x<<i)%M for i in range(45))
def both(x):return min(rot(x),rot(pow(x,-1,M)))
def main():
    primes=[7,31,73,151,631,23311]
    assert prod(primes)==M and all(all(p%k for k in range(2,isqrt(p)+1)) for p in primes)
    assert power(2,M)==1 and all(power(2,M//p)!=1 for p in primes)
    assert len([r for r in range(14*K) if r==rowinv(r)])==4
    assert len([r for r in range(14*K) if r<=rowinv(r)])==163172
    C=families()
    reps={normalized(d) for d in C}
    assert len(reps)==28 and len(set(map(rot,C)))==53 and len(set(map(both,C)))==27
    with open('pending.txt') as src:
        rows=[tuple(map(int,line.split())) for line in src]
    assert len(rows)==len(set(rows))==30
    assert reps<=set(rows)
    need={expand(*r) for r in set(rows)-reps}
    assert {both(x) for x in need}=={both(33025),both(1610579967)}
    assert both(33025)!=both(1610579967)
    with open('direct.csv') as src:
        for line in src:
            d,x,y=map(int,line.split(','))
            assert 0<=x<=M and 0<=y<=M and x^y>1
            assert power(x,d)^power(x^1,d)==power(y,d)^power(y^1,d)
            need.remove(d)
    assert not need
    assert {expand(*r) for r in reps}<=C
    assert {both(expand(*r)) for r in reps}==set(map(both,C))
    for d in sorted(set(map(both,C))):print(d)
if __name__=='__main__':
    if not __debug__:raise ValueError('Assertions are required')
    main()
