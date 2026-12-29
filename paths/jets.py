"""Truncated comparison for the residual tied indirect links.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from fractions import Fraction as Rat
from math import lcm
from extra import two, test

# F_256, X^8+X^4+X^3+X^2+1, verified by checking the order of X.
EXP = [1]
for _ in range(255):
    v = EXP[-1] << 1
    EXP.append(v ^ (0x11d if v & 256 else 0))
assert len(set(EXP[:-1])) == 255 and EXP[-1] == 1
LOG = {v: k for k, v in enumerate(EXP[:-1])}
assert 0 not in LOG


def mul(a,b):
    return EXP[(LOG[a]+LOG[b])%255] if a and b else 0


def inv(a):
    return EXP[(-LOG[a])%255]


class Series:
    def __init__(self, seq):
        self.v = seq + [0]*(N+1-len(seq))

    def __add__(self, rhs):
        return Series([x^y for x,y in zip(self.v,rhs.v)])

    def scale(self, a):
        return Series([mul(a,x) for x in self.v])

    def __mul__(self, rhs):
        z = [0]*(N+1)
        for i,x in enumerate(self.v):
            if x:
                for j,y in enumerate(rhs.v[:N+1-i]):
                    z[i+j] ^= mul(x,y)
        return Series(z)

    def __pow__(self, t):
        assert self.v[0]==1
        r = Rat(t)
        mod = 1<<N.bit_length()
        a = r.numerator * pow(r.denominator,-1,mod)%mod
        base, out = self, one
        while a:
            if a&1:
                out = out*base
            base = base*base
            a >>= 1
        return out


def compare(key,code,multiplier=1):
    a,b,c,den = key
    i=code-4
    k=2-i
    A,D,P=[Rat(t,den) for t in (a-den, (b,2*c)[i], (c,b)[i])]
    m,d = two(A),two(P)
    p,q = 2*d*d, k*d
    assert m*m<=p*q and two(D)==m*p
    assert test(*key,code)=="pass later"
    M,L,rho=A/m,P/d,D/p
    n=A**3+k*k*D**3/2+2*k*P**3-3*k*A*D*P
    r=(A*A-k*D*P)/n
    t=k*(2*P**2-A*D)/(2*n)
    assert (2*d*t==m*r+m+1 if m*m==p*q else (m-1)*2*d*t==-1)

    powers=(p*t, d*r, d*(r+1))
    scale=lcm(*(x.denominator for x in powers))
    def frac(x):
        v=EXP[int(multiplier*x*scale)%255]
        return mul(v,inv(1^v))

    B,C,E=map(frac,powers)
    assert E!=C
    Y=Series([0,1])

    def pair(delta):
        eta=(one+delta)**(-L/M)*(one+Y)**(-rho/M)+one
        return eta, (one+eta,one+Y,one+delta), (one+eta.scale(C),one+Y.scale(B),one+delta.scale(C))

    def row(factors, exponents):
        z=one
        for f,h in zip(factors,exponents):
            z=z*f**h
        return z

    def residual(delta):
        eta,x,z = pair(delta)
        exps=(d*k*D/m,L,A)
        return one+(((one+delta)*row(x,exps))+one).scale(E)+(one+delta.scale(C))*row(z,exps)

    delta=Series([])
    for _ in range(N):
        delta=delta+residual(delta).scale(inv(E^C))
    assert not any(residual(delta).v)
    eta,x,z=pair(delta)
    assert row(x,(M,rho,L)).v==one.v
    f=one+row(z,(M,rho,L))**(-1)
    exps=(p*k*P/m,A,p*k*D/(2*d))
    g=one+(one+((one+Y)*row(x,exps)+one).scale(B))*(row(z,exps)*(one+Y.scale(B)))**(-1)
    assert not any(g.v[:m]) and g.v[m]
    term=one
    for j in range(1,N+1):
        if j%m==0:
            term=term*g
            f=f+term.scale(mul(f.v[j],inv(term.v[j])))
        elif f.v[j]:
            return j, f.v[j]
    return 0,0


N=24
one=Series([1])

# Representative in the orientation where the path through row 2 is shortest.
examples = [
    ((13,20,1,43),4,(5,104)),
    ((67,-26,48,127),5,(6,160)),
    ((43,-4,7,45),4,(5,171)),
    ((45,12,-7,51),4,(5,164)),
    ((151,78,16,131),5,(6,144)),
]
for key, code, expected in examples:
    value = compare(key, code)
    print(key, code, value)
    assert value == expected
