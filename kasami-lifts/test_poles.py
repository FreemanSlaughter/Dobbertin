"""Small binary-polynomial checks on the pole multiplicities.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd


def mul(x,y):
    z=0
    while y:
        b=y&-y
        z^=x<<(b.bit_length()-1)
        y-=b
    return z


def power(x,n):
    y=1
    while n:
        if n&1:
            y=mul(y,x)
        n>>=1
        x=mul(x,x)
    return y


def divide(a,b):
    assert b
    q=0
    while a.bit_length()>=b.bit_length():
        k=a.bit_length()-b.bit_length()
        q^=1<<k
        a^=b<<k
    return q,a


def common(a,b):
    while b:
        a,b=b,divide(a,b)[1]
    return a


def exact(a,b):
    q,r=divide(a,b)
    assert r==0
    return q


def root(a):
    x=0
    while a:
        b=a&-a
        j=b.bit_length()-1
        assert j%2==0
        x^=1<<(j//2)
        a-=b
    return x


def derivative(a):
    return (a&int('10'*((a.bit_length()+1)//2),2))>>1


def multiplicities(a):
    # Squarefree decomposition in F2[C].
    d=common(a,derivative(a))
    w=exact(a,d)
    i=1
    while w!=1:
        z=common(d,w)
        v=exact(w,z)
        if v!=1:
            yield i,v.bit_length()-1
        w=z
        d=exact(d,z)
        i+=1
    if d!=1:
        for j,n in multiplicities(root(d)):
            yield 2*j,n


D=[0,2]
for k in range(2,600):
    D.append((D[-1]<<1)^D[-2])

for s in (4,8,16):
    E=s*s-s+1
    g=s*s+s+1
    cases=0
    for j in range(1,6):
        for i in range(1,2*g+5):
            if gcd(i,j)!=1 or (j==1 and i in (E,g)):
                continue
            numerator=power(D[j],E)
            denominator=numerator^D[i]
            denominator=exact(denominator,common(numerator,denominator))
            if i*j%2==0:
                assert denominator>1 and common(denominator,derivative(denominator))==1
            else:
                H=root(denominator)
                assert H.bit_length()-1==(max(i,j*E)-1)//2
                data=list(multiplicities(H))
                assert all(w<=s+1 for w,n in data)
                assert any(gcd(w,s+1)==1 for w,n in data)
                assert sum(n for w,n in data if w>1)<=s-1
                assert all(w==1 or w==s+1 or w&(w-1)==0 for w,n in data)
                if j==1 and i<E:
                    assert sum(n for w,n in data if w==s+1)<(s-2)//2
            cases+=1
    print('s',s,'checked',cases,'fractions')
