"""Polynomial checks of the trace criterion for a Dobbertin derivative.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Each coefficient comparison takes place in a binary polynomial ring.
No localization or division by a variable is used.
"""


class Polynomial:
    # A set of monomials, each encoded by a base-256 digit per variable.
    def __init__(self,terms):
        self.terms=terms
        if terms:
            assert all(max(t.to_bytes(10,'little'))<128 for t in terms)

    @staticmethod
    def convert(value):
        if isinstance(value,Polynomial):
            return value
        assert value in (0,1)
        return Polynomial({0} if value else set())

    def __add__(self,other):
        return Polynomial(self.terms^self.convert(other).terms)

    __radd__=__add__

    def __mul__(self,other):
        result=set()
        right=self.convert(other).terms
        for x in self.terms:
            result.symmetric_difference_update(x+y for y in right)
        return Polynomial(result)

    __rmul__=__mul__

    def __pow__(self,n):
        assert n>=0
        if not n:
            return self.convert(1)
        if n%2:
            return self*(self**(n-1))
        return Polynomial({2*t for t in (self**(n//2)).terms})

    def __eq__(self,other):
        return self.terms==self.convert(other).terms


def variables(n):
    return [Polynomial({256**i}) for i in range(n)]


def symmetric(a,b,A,AA,B,BB):
    # Double letters denote barred variables.
    p=a*b
    u=a+b
    r1=A+AA
    r2=B+BB+A*AA+p
    r3=(A+a)*BB+(AA+b)*B
    r4=B*BB+b*A*B+a*AA*BB+p*(a*AA+b*A)+p*r2
    r5=a*BB**2+b*B**2+p*(a*AA**2+b*A**2)+p**2*u
    return r1,r2,r3,r4,r5


def coefficients():
    a,b,A,AA,B,BB,v=variables(7)
    p=a*b
    f=[a*p**2,a*p*AA,a*BB,B,A,1]
    fv=sum(co*v**i for i,co in enumerate(f))
    # v^5 f(p/v)
    rev=sum(co*p**i*v**(5-i) for i,co in enumerate(f))
    r=(1,*symmetric(a,b,A,AA,B,BB))
    # Clear v^5 to work entirely with nonnegative exponents.
    rhs=sum(co*v**i*(v**2+p)**(5-i) for i,co in enumerate(r))
    assert fv*rev==a*p**2*rhs
    assert sum(co*a**i for i,co in enumerate(f))==a**3*((a+b)**2+a*A+b*AA+B+BB)
    X,Y,Z,R,S,u,t=variables(7)
    shifted=((t+u)**5+X*(t+u)**4+Y*(t+u)**3+Z*(t+u)**2+R*(t+u)+S)
    assert shifted==(t**5+(X+u)*t**4+Y*t**3+(Z+u*Y)*t**2+(R+u**2*Y+u**4)*t
                     +S+u*R+u**2*Z+u**3*Y+u**4*X+u**5)
    C=1+Y+X*Z+X**2*(R+X*S)
    assert 1+X**2*C==1+X*X+X**2*Y+X**3*Z+X**4*R+X**5*S
    print('Reciprocal coefficients, translation and denominator checked.')


def elimination():
    # Free parameters for the norm equation, including all singular loci.
    a,b,w,ww,H,J=variables(6)
    u,p=a+b,a*b
    A,AA=w+a,ww+b
    B,BB=H+a*w+u**2,1+H+b*ww+u**2
    assert B+BB==1+u**2+a*A+b*AA
    r1,r2,r3,r4,r5=symmetric(a,b,A,AA,B,BB)
    X=r1+u
    Y=r2
    Z=r3+u*Y
    R=r4+u**2*Y+u**4
    S=r5+u*R+u**2*Z+u**3*Y+u**4*X+u**5
    T,V=H**2+H,a+u*H
    L=1+Y+X*Z+Z**2
    C=1+Y+X*Z+X**2*(R+X*S)
    assert X==w+ww and w*ww==1+Y+u*X and X*H==Z+w+u
    assert X**2*T==L+u**2 and p==V**2+u*V+u**2*T
    assert r4==T+X*V+X**2*p+X*u**3+u**2+u**4
    assert r5==u*T+V+X**2*p*u+u**5
    assert (1+X*u)*V==S+u**2*Z+u**3
    assert X**2*V**2==R+X*S+T+Z**2*u**2+u**4
    assert T==R+X*S+(X*S)**2+u**2*C
    assert (1+X**2*C)*T==R+X*S+(X*S)**2+L*C
    assert (1+X**2*C)*u**2==C+(Z+X**2*S)**2
    assert (1+X*u)**2*V**2==(1+X*u)**2*(S**2*(1+X*u)**2+C*u**4)
    assert X**2*V**2==X**2*(S**2*(1+X*u)**2+C*u**4)
    print('All elimination identities checked without division.')
    a0=X*(V+u)+u*(Z+u)
    b0=V*(Z+u)+u**2+u*X*T
    assert a0==a*w+b*ww and B==(1+a0)*H+b0 and a*w==a0*H+b0+u**2
    f=[a*p**2,a*p*AA,a*BB,B,A,1]
    changed=sum(co*a**i*(J+1)**i*J**(5-i) for i,co in enumerate(f))
    def quintic(J):
        return J**5+(H+a0)*J**4+(1+a0)*J**3+B*J**2+a*w*J+a**2
    assert changed==a**3*quintic(J)
    assert quintic(J+H)==(J**5+a0*J**4+(1+a0)*J**3+b0*J**2
                          +(T**2+a0*T+b0+u**2)*J+a0*T**2+(b0+u**2)*T+V**2)
    print('Inverse quintic identities checked.')


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    coefficients()
    elimination()
