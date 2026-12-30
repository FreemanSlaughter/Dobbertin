"""Short rank certificates for the 30 strictly indirect cases.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Use Python 3.10 or later with assertions enabled.
"""
from collections import Counter
from fractions import Fraction
from math import lcm

if not __debug__:
    raise SystemExit('Run with assertions enabled.')

CASES = {
    2: (-11,-9,-7,-5,-3,-1,3,5,7,9),
    4: (-13,-11,-9,-7,-5,-3,-1,3,5,7,9),
    16: (-17,-7,-5,-3,-1,3,5,7,9),
}
N = 64
MOD = 1 << N.bit_length()

# F_256 with primitive element X modulo X^8+X^4+X^3+X^2+1.
# All 255 nonzero residues are powers, proving irreducibility as well.
EXP = [1]
for _ in range(255):
    a = EXP[-1]<<1
    EXP.append(a^0x11d if a>=256 else a)
assert EXP[-1]==1 and set(EXP[:-1])==set(range(1,256))
LOG = {a:i for i,a in enumerate(EXP[:-1])}
PROD = [[EXP[(LOG[x]+LOG[y])%255] if x*y else 0 for x in range(256)] for y in range(256)]


def inv(x):
    return EXP[-LOG[x]%255]


def frac(t):
    u = EXP[t%255]
    return PROD[u][inv(u^1)]


class Series:
    def __init__(self,x=()):
        self.c = list(x)+[0]*(N+1-len(x))

    def __add__(self,other):
        return Series([a^b for a,b in zip(self.c,other.c)])

    def scale(self,t):
        row = PROD[t]
        return Series([row[a] for a in self.c])

    def __mul__(self,other):
        c = [0]*(N+1)
        for i,a in enumerate(self.c):
            if a:
                row = PROD[a]
                for j,b in enumerate(other.c[:N+1-i]):
                    c[i+j] ^= row[b]
        return Series(c)

    def square(self):
        c = [0]*(N+1)
        for j,a in enumerate(self.c[:1+N//2]):
            c[2*j] = PROD[a][a]
        return Series(c)

    def __pow__(self,n):
        assert self.c[0]==1
        t = Fraction(n)
        s = t.numerator * pow(t.denominator,-1,MOD)%MOD
        out,base = ONE,self
        while s:
            if s&1:
                out = out*base
            s >>= 1
            if s:
                base = base.square()
        return out

    def order(self):
        return next((i for i,v in enumerate(self.c) if v),N+1)


ONE = Series([1])
Y = Series([0,1])


def rank(F,G):
    """Gaussian elimination with the span closed under multiplication by F,G."""
    pivot = {}
    todo = [ONE]
    while todo:
        row = todo.pop()
        while (j:=row.order())<=N:
            if j not in pivot:
                pivot[j] = row.scale(inv(row.c[j]))
                todo.extend((row*F,row*G))
                break
            row = row+pivot[j].scale(row.c[j])
    return len(pivot)


def parameters(m,z):
    den = z**3-12*m*z+8*m*(m+1)
    M,U,L = [Fraction(t,den) for t in (z-2,z-2*m,4*m-z*z)]
    assert all(r.numerator%2 and r.denominator%2 for r in (M,U,L))
    assert 2*m*M+z*U+L == z*M+2*U+L == 0
    assert 4*m*(U+M)+z*L == -1
    return M,U,L


def reduced_ratio(m,z):
    M,U,L = parameters(m,z)
    kappa,d = {2:(1,1),4:(2,1),16:(1,2)}[m]
    p,q = 2*d*d,kappa*d
    assert p*q==m
    D,P = 2*p*U,d*L
    B,C = (D,P) if kappa==2 else (P,D/2)
    vals = (1+2*m*M,B,C)
    den = lcm(*(v.denominator for v in vals))
    return tuple(int(v*den) for v in vals)+(den,)


def check(m,z):
    M,U,L = parameters(m,z)
    E,B = frac(1),frac(z)
    C = PROD[E][E]
    assert E!=B and E!=C

    def data(delta):
        S = (ONE+Y)**(-M/L)*(ONE+delta)**(-U/L)+ONE
        X = S.square()
        return S,[ONE+X,ONE+Y,ONE+delta],[ONE+X.scale(C),ONE+Y.scale(B),ONE+delta.scale(C)]

    def row(v,i,j,k):
        return v[0]**i * v[1]**j * v[2]**k

    def residual(delta):
        _,v,w = data(delta)
        e = (2*m*U,L,1+2*m*M)
        return ONE+(row(v,*e)+ONE).scale(E)+row(w,*e)

    delta = Series()
    for _ in range(N):
        err = residual(delta)
        if not any(err.c):
            break
        delta = delta+err.scale(inv(E^C))
    assert not any(residual(delta).c)
    S,v,w = data(delta)
    assert row(v,L,2*M,2*U).c==ONE.c
    e = (1+2*m*M,2*U,L)
    F = ONE+(ONE+(row(v,*e)+ONE).scale(C))*row(w,*e)**(-1)
    G = ONE+(ONE+S.scale(E))**(-L)*w[1]**(-M)*w[2]**(-U)
    assert G.square().c==(ONE+row(w,L,2*M,2*U)**(-1)).c
    first_odd = next(i for i in range(1,N+1,2) if F.c[i])
    dim = rank(F,G)
    assert dim>N//2+1
    return F.order(),G.order(),first_odd,dim


if __name__=='__main__':
    counter = Counter()
    print('m z ord_F ord_Groot first_odd_F rank numerator_coefficients denominator')
    for m,values in CASES.items():
        for z in values:
            data = check(m,z)
            print(m,z,*data,*reduced_ratio(m,z))
            counter[data[-1]] += 1
    print('Ranks',sorted(counter.items()))
    assert sum(counter.values())==30
