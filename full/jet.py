"""Truncated series certificates. Freeman Slaughter, University of South Florida, fslaughter@usf.edu."""
from fractions import Fraction as F
if not __debug__:
    raise SystemExit("Enable assertions.")
N=10
# Powers of X modulo X^13 + X^4 + X^3 + X + 1.
M=8191
exp=[1]
for _ in range(M):
 t=exp[-1]*2
 exp.append(t if t<=M else t^0x201b)
assert len(set(exp))==M and exp.pop()==1
log={x:i for i,x in enumerate(exp)}
exp=exp*2
def mul(a,b):return exp[log[a]+log[b]] if a and b else 0
def inv(a):return exp[M-log[a]]
def product(a,b):
 z=[0]*N
 for i,x in enumerate(a):
    if x:
        X=log[x]
        for j,y in enumerate(b[:N-i]):
            if y:z[i+j]^=exp[X+log[y]]
 return z

def power(a,n):
 z=[1]+[0]*(N-1)
 assert a[0]==1
 n=F(n); h=1<<(N-1).bit_length()
 n=n.numerator*pow(n.denominator,-1,h)%h
 while n:
    if n&1:z=product(z,a)
    n>>=1
    if n:
        b=[0]*N
        for i in range((N+1)//2): b[2*i]=mul(a[i],a[i])
        a=b
 return z
def frac(k):
 if k%M==0:raise ArithmeticError
 t=exp[k%M]
 return mul(t,inv(1^t))
def scal(k,a):
 return [1]+[mul(k,y) for y in a[1:]]
def orders(F,G):
 def ord1(t):return next((i for i,a in enumerate(t) if a),N)
 bases={}
 q=[F,G]
 while q:
    a=q.pop()[:]
    while (h:=ord1(a))<N:
        if h not in bases:
            bases[h]=a
            for x in [F,G]:
                if h+ord1(x)<N:q.append(product(x,a))
            break
        b=bases[h]; c=mul(a[h],inv(b[h]))
        a=[s^mul(c,t) for s,t in zip(a,b)]
 return sorted(bases)

def run(k,m):
 # T represents T(v)/T(0) and v represents 1+v.
 z=1+k-k*k
 alpha=F(z-1,k-1)
 gamma=F(z-m*k,k-1)
 E=frac(1); C=frac(k);B=frac(z)
 v=[1,1]+[0]*(N-2)
 T=[1]+[0]*(N-1)
 def row(x,a,b):
    return product(scal(x,product(power(T,a),power(v,b))),product(power(scal(E,T),-a),power(D,-b)))
 for _ in range(N):
    D=product(scal(C,product(power(T,k),v)),power(scal(E,T),-k))
    j=row(B,z,gamma);j[0]^=1
    T=[a^mul(inv(B^E),s) for a,s in zip(T,j)]
 assert not any(j)
 f=row(C,k,1-alpha);g=row(E,1,-alpha)
 f[0]^=1;g[0]^=1
 basis=[0]+orders(f,g)
 print("m mod 8 =",m%8,"orders",basis,"dimension",len(basis))
 assert len(basis)>=6

if __name__=="__main__":
    for m in (2,4,8):
        run(2,m)
