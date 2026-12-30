"""Symbolic coefficient comparison in the m=2 equality case.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from fractions import Fraction
from itertools import product
from math import gcd

if not __debug__:
    raise SystemExit("Enable assertions.")


def mul(a,b):
    z=set()
    for i,j in a:
        z ^= {(i+k,j+l) for k,l in b}
    return z


# Denominator factors 1+c, 1+e, c+e^3 and c+e.
factors=[{(0,0),(1,0)},{(0,0),(0,1)},{(1,0),(0,3)},{(1,0),(0,1)}]


class R:
    def __init__(self,num,den=(0,0,0,0)):
        self.num=num
        self.den=den if num else (0,0,0,0)

    def __bool__(self):
        return bool(self.num)

    def __mul__(self,y):
        return R(mul(self.num,y.num),tuple(a+b for a,b in zip(self.den,y.den)))

    def __pow__(self,n):
        assert 0<=n<=3
        z=unit
        for _ in range(n):
            z=z*self
        return z

    def lift(self,d):
        z=self.num
        for f,a,b in zip(factors,d,self.den):
            for _ in range(a-b):
                z=mul(z,f)
        return z

    def __add__(self,y):
        d=tuple(map(max,self.den,y.den))
        return R(self.lift(d)^y.lift(d),d)

    def __rmul__(self,k):
        return self if k%2 else zero


zero,unit=R(set()),R({(0,0)})
C=R({(1,0)},(1,0,0,0))
B=R({(0,3)},(0,0,1,0))
E=R({(0,1)},(0,1,0,0))
invEC=R(mul(factors[0],factors[1]),(0,0,0,1))
H=(E+B)*invEC

N=5


class S:
    """Truncated power series in Y to degree five."""
    def __init__(self,a):
       self.x = a+[zero]*(N+1-len(a))
    def plus(self,y):
       return S([a+b for a,b in zip(self.x,y.x)])
    def scale(self,k):
       return S([a*k for a in self.x])
    def __mul__(self,y):
       return S([sum((a*b for a,b in zip(self.x,y.x[i::-1]) if a and b),zero) for i in range(N+1)])
    def __pow__(self,n):
       assert self.x[0].num == unit.lift(self.x[0].den)
       r=Fraction(n)
       n=r.numerator*pow(r.denominator,-1,8)%8
       a=self; z=one
       while n:
           if n&1:z=z*a
           n>>=1
           if n:
               q=[zero]*(N+1)
               for i in range(N//2+1):q[2*i]=a.x[i]**2
               a=S(q)
       return z
    __add__=plus


one=S([unit]); y=S([zero,unit])


def calc(M,L,Z):
    d1=H
    u=(L//2)%2
    d2=(H*(E+C*B)+u*(E+B**2)+H**2*(E+C**2))*invEC
    d3=((E+C**3)*H**3+(E+C**2*B)*H**2+(E+C*B)*d2+u*((E+C*B**2)*H+(E+B**3)))*invEC
    D=S([zero,d1,d2,d3])
    A=(one+D)**Fraction(-L,M)*(one+y)**Fraction(-2*Z,M)+one
    O,U,V=one+A.scale(C),one+y.scale(B),one+D.scale(C)
    F=one+O**(-M)*U**(-2*Z)*V**(-L)
    G=one+(one+((one+y)**(2*M+1)*(one+A)**(2*L)+one).scale(B))*O**(-2*L)*U**(-1-2*M)
    for i in [3,5]:
       z=F.x[i]*G.x[2]+F.x[2]*G.x[i]
       if i==3: assert not z
       if i==5: return z


def lines(z):
    assert z.num
    i,j=min(z.num)
    seen=set()
    for a,b in z.num-{(i,j)}:
        p,q=b-j,i-a
        g=gcd(p,q)
        if p<0 or (p==0 and q<0):
            g=-g
        p,q=p//g,q//g
        if (p,q) in seen:
            continue
        seen.add((p,q))
        if p*q*(p-q)*(3*q-p)*(3*q-2*p)*(2*q-p)==0:
            continue
        t=set()
        for u,v in z.num:
            t ^= {u*p+v*q}
        if not t:
            yield p,q


for M,L,Z in product([1,3,5,7],[1,3,5,7],[1,3]):
    if M%4!=L%4:
        continue
    z=calc(M,L,Z)
    assert not list(lines(z))
    print(M,L,Z,len(z.num))
