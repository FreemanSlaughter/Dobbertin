"""Integer bounds and a direct example for the Gold-shift test.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd, isqrt


def norm_table():
    rows = []
    for k in range(20,24):
        for m in range(2,9):
            n = m*k
            q = 1 << n
            h = (1 << m)-1
            if q >= 65536*h**18:
                continue
            if (m,k)==(4,20):
                assert q >= 65536*5**18
                continue
            b = next(i for i in range(1,n//2) if gcd(i,n)==1 and
                     q < (4*(1 << i)*h**2*(h-1))**2)
            A = isqrt(q)+1
            C = isqrt(isqrt(q))+1
            upper = 8+(h**3-1)*A*(16*(1 << (n-2*b))+12+7*C)
            assert upper < q
            rows.append((m,k,b,n-2*b))
    assert len(rows)==11
    print("m k b0 n-2b0")
    for row in rows:
        print(*row)


def example():
    # Beyond the line estimate, n=69 and h=7 meet the uniform bound.
    n,b,h = 69,34,7
    B,S,q = 1 << b,1 << (n-2*b),1 << n
    M = q-1
    d = B+1+M//h
    assert M//gcd(M,d-B-1)==h and q >= 65536*h**18
    assert q < (4*B*h**2*(h-1))**2
    def mul(x,y):
        z=0
        while y:
            if y&1:
                z^=x
            y>>=1
            x<<=1
            if x>=q:
                x^=mod
        return z
    def pw(x,e):
        y=1
        while e:
            if e&1:
                y=mul(y,x)
            x=mul(x,x)
            e>>=1
        return y
    def poly_gcd(x,y):
        while y:
            if x.bit_length()<y.bit_length():
                x,y=y,x
            x^=y << (x.bit_length()-y.bit_length())
            x,y=y,x
        return x
    def irr():
        return pw(2,q)==2 and all(poly_gcd(mod,pw(2,1 << m)^2)==1 for m in (3,23))
    for tail in range(1,10000,2):
        mod=q+tail
        if irr():
            break
    assert irr()
    def inv(x):
        assert x
        return pw(x,M-1)
    def chi(x):
        return pw(x,M//h)
    a=next(i for i in range(2,100) if chi(i)!=1)
    r=chi(a)
    alpha=pw(r,B*S)
    c=inv(r^alpha)
    for t in range(1,20000):
        x=mul(c,pw(t,B)^t^1^r)
        y=t^mul(alpha,x)
        if min(x,y)<2:
            continue
        vx,vy=chi(x),chi(y)
        if vx==chi(x^1)==mul(r,vy) and vy==chi(y^1):
            break
    else:
        raise AssertionError('no example in range')
    assert x^y>1 and pw(x,d)^pw(x^1,d)==pw(y,d)^pw(y^1,d)
    assert pw(y,B)^y^1==mul(r,pw(x,B)^x^1)
    for f in (mul(x,inv(x^1)),mul(y,inv(y^1)),mul(x,inv(mul(a,y)))):
        Y=pw(f,pow(h,-1,M//h))
        Z=pw(Y,B*S)
        assert pw(Y,h)==f and pw(Z,B)==Y
    print("n b h d polynomial tail parameter x y")
    print(n,b,h,d,tail,t,x,y)


if __name__=='__main__':
    norm_table()
    example()
