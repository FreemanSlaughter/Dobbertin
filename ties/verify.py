"""Finite algebra checks for the three tied order-four proofs.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
Run with assertions enabled. No external dependencies.
"""
from random import Random
from fractions import Fraction as Q

if not __debug__:
    raise SystemExit('Enable assertions.')
rng = Random(45768)
M = 8191
powers = []
x = 1
for i in range(M):
    powers.append(x)
    x <<= 1
    if x > M:
        x ^= 8219  # X^13+X^4+X^3+X+1
logs = {x:i for i,x in enumerate(powers)}
assert x == 1 and len(logs)==M


class F(int):
    def __add__(x,y):
        return F(int(x)^int(y))
    __radd__ = __add__
    def __mul__(x,y):
        return F(0) if not (x and y) else F(powers[(logs[x]+logs[y])%M])
    __rmul__ = __mul__
    def __pow__(x,n):
        if isinstance(n,Q):
            n = n.numerator*pow(n.denominator,-1,M)
        if not x:
            if n<0:
                raise ZeroDivisionError
            return F(int(not n))
        return F(powers[(logs[x]*n)%M])
    def __truediv__(x,y):
        return x*F(y)**(-1)
    def __rtruediv__(x,y):
        return F(y)*x**(-1)


def rnd():
    return F(rng.randrange(2,M+1))


def raw(kind,m,T=1,v=1):
    # Generic points, away from the critical intersection. Start with
    # the two raw lists and renormalize to the parameters in each note.
    data = [[rnd() for _ in range(4)] for j in range(2)]
    sums=[]
    for a,b,c,d in data:
        X = [a,b,c,d,a**m,b**m,c**m]
        q,p=[],[]
        for i in range(4):
            if kind=='line':
                y=X[i]*X[i+3]**Q(T,m)
                z=y*X[i+2]/X[i+1]
            else:
                y=X[i]**v*X[i+3]
                if kind=='point':
                    y/=X[i+1]
                z=y*X[i+1]/X[i+2]
            q.append(y)
            p.append(z)
        sums.append(q+p)
    q0,q1,q2,q3,p0,p1,p2,p3=[x+y for x,y in zip(*sums)]
    if not all((q0,q1,q2,q3,p0,p1,p2,p3)):
        raise ZeroDivisionError
    if kind=='line':
        k,lam=p0/q0,p1/q1
        gam=(q2/k)**Q(1,T+1)
        C=q1/(gam*q0**T*(k*gam*lam)**(-T*T//m))
        V1=q3/(k**(T+1)*lam*gam**(T+1))
        E=p3/(k**(T+1)*lam*gam**(T+1)*(k*gam*lam)**T*gam**m/q0**m)
        H1=p2/(k*gam**(T+1)*q0**m/(k*gam*lam)**(T+1))
        expected=[1,0,1,C,0,V1,E,H1]
    elif kind=='last':
        k,lam=q0/p0,q1/p1
        sig=p0/lam
        gam=(q2/k**v)**Q(1,v+m)
        C=q1/(gam**v*(sig/gam)**Q(m,v))
        V1=q3/(k**(m+v)*lam**v*gam**(v+m))
        U1=p3/(k**(m+v)*lam**v*q1)
        H=p2/(k**v*gam**(v+m)*k*lam*gam*(sig/gam)**Q(-m,v))
        expected=[1,0,1,C,0,V1,U1,H]
    else:
        k,lam=q0/p0,q1/p1
        sig=p0/lam
        gam=p3/(k**(m+1)*lam)
        U1=k*q1/sig**m
        V1=lam*q2/gam**m
        C=q3*sig**m/(k**(m+1)*lam*gam**(m+1))
        H=C+p2*sig**m/(k*gam**(m+1))
        expected=[1,0,U1,0,1,V1,C,H]
    got=[]
    for j,(a,b,c,d) in enumerate(data):
        B=b/gam
        e=c/(k*b)
        l=d/(c*lam)
        # Here e and l are the factors 1+e and 1+l of the text.
        if kind=='line':
            A=sums[j][0]/q0
            J=T*T//m
            D=B**(1+T)*e
            R=B**(1-J)*A**T*(e*l)**(-J)
            got.append([A,A*(1+e),D,R,R*(1+l),D*e**T*l,
                        D*B**(T+m)/A**m*e**(2*T)*l**(1+T),
                        A**m*e**(-T)*l**(-1-T)])
        elif kind=='last':
            A=a**v*b*l/sig
            D=B**(v+m)*e**v
            R=B**(v-Q(m,v))*A**Q(m,v)*l**Q(-m,v)
            got.append([A,A*(1+e),D,R,R*(1+l)/l,D*e**m*l**v,
                        R/C*e**(v+m)*l**v,
                        D*B**(1+Q(m,v))*A**Q(-m,v)*e*l**(1+Q(m,v))])
        else:
            A=a/sig
            W,Z=A**m,B**m
            got.append([A*l,A*l*(1+e),W/e,W*(1+l)/(e*l),
                        B*e**(m+1)*l,Z/l,B*Z*e**(m+1)*l/W,
                        B*Z/W*e*(l*e**m+1)])
    assert [x+y for x,y in zip(*got)]==expected, (kind,v,[x+y for x,y in zip(*got)],expected)


def point(m):
    x,b=rnd(),rnd()
    X,Y=x**m,b**m
    C=b*Y/X+(b+1)*(Y+1)/(X+1)
    phi=(b*Y/X*(X+1)+(b+1)*(Y+1)/(X+1)*X)/(X+Y)
    assert phi==(C*(X*X+Y)+Y*(Y+1))/(X+Y)**2
    if m==2:
        assert (X+Y)*phi+b*(b+1)==(b**3+X*X+b*(b+1)*X)/(X*(X+1))
    return bool((C+1)*(Y*(Y+1)+(int(m==2)*(X+Y)**2*phi**2)))


def first(m,T):
    x,b=rnd(),rnd()
    j=T&-T
    alpha,beta=int(j>=m),int(j<=m)
    W=x**m
    w=W/(1+W)
    t=Q(T,m)
    delta=b**(1+T)
    rho=b**(1-T*T//m)*w**t
    z=b**(T+m)/w
    assert rho==delta*z**(-t)
    D,L=delta/(1+delta),rho/(1+rho)
    phi=(W+L)/(D+L)
    if D==W or L==W or L==x:
        raise ZeroDivisionError
    def affine(U):
        return (U*z/W+(U+1)/(W+1))/(1+z)
    dD=alpha*affine(D)
    dL=alpha*affine(L)
    assert alpha+(1+phi)*dL+phi*dD==0
    g1=dD/D+dL/L+beta/x**j
    g2=dD/(D+1)+dL/(L+1)+beta/(x+1)**j
    c=g1+g2
    d=x*g1+(x+1)*g2
    h=W+x**j+phi*(D+x**j)
    ob=(F(alpha)+beta+phi*(dD+beta))*d**j+beta*h*c**j
    if j<m:
        assert ob==(1+phi)*c**j*(x**(j*j)+L)
    if j>m:
        assert ob==(1+phi)*dL*d**j
    if j==m:
        assert W*(1+z)*g1==1+z+b**(m-1)/z*(1+z**t)
        assert (W+1)*(1+z)*g2==1+z+b**(1-m)*z**2*(1+z**(-t))
        assert ob/phi==(D+W*dD)*g1**m+(1+D+(W+1)*dD)*g2**m
        assert (D+W*dD)/(1+D+(W+1)*dD)==w/z
    return bool(ob)


def last(m,v):
    x,b=rnd(),rnd()
    W=x**m
    delta=b**(v+m)
    D=delta/(1+delta)
    rho=b**(v-Q(m,v))*(x/(x+1))**Q(m,v)
    L=rho/(1+rho)
    if v!=-1:
        return b**(v+m+1+Q(m,v)) != (x/(x+1))**(1+Q(1,v))
    C=D/W+(D+1)/(W+1)
    assert D==W+C*W*(W+1)
    assert L==W+1+1/C
    return bool(C*(L**m+W**2)*(W+L))


def count(f, *args):
    good=0
    for _ in range(16):
        try:
            if f(*args) is not False:
                good+=1
        except ZeroDivisionError:
            pass
    assert good>0
    return good


if __name__=='__main__':
    nrows=0
    for u in [1,3,5,7]:
        m=2**u
        pt=count(raw,'point',m)+count(point,m)
        line=lastline=0
        for s in range((u+1)//2,u+2):
            for t in [-3,-1,1,3]:
                T=t*2**s
                line+=count(raw,'line',m,T)+count(first,m,T)
        for v in [-7,-3,-1,1,3,7]:
            lastline+=count(raw,'last',m,1,v)+count(last,m,v)
        print('u',u,'point',pt,'first line',line,'second line',lastline)
        nrows+=pt+line+lastline
    print('Total successful algebra checks',nrows)
