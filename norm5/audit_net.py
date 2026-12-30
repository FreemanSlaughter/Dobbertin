"""Check all quintic-system identities polynomially in characteristic two.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import permutations
from functools import reduce
from operator import mul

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



def prod(xs):
    return reduce(mul,xs,1)

def brackets(p,q):
    return p[0]*q[1]+p[1]*q[0]

def add(p,q):
    return p[0]+q[0],p[1]+q[1]

def scale(k,p):
    return k*p[0],k*p[1]

if __name__=='__main__':
    U,V,a,b,c,h1,h2,h3,h4=variables(9)
    zero=0*a
    t=[a,b,c,a+b+c]
    h=[h1,h2,h3,h4]
    T=(U,V)
    v=[(0,1),(1,0),(1,1),(0,0)]
    r={(i,j):add(scale(t[j],v[i]),scale(t[i],v[j]))
           for i,j in permutations(range(4),2)}
    for i,j,k,l in permutations(range(4)):
        assert brackets(r[i,j],r[i,k])==t[3]*t[i]
        assert brackets(r[i,j],r[k,l])==t[3]*(t[i]+t[j])
        assert add(r[i,j],r[i,k])==r[i,l]
        assert add(scale(t[i],r[j,k]),scale(t[j],r[i,k]))==scale(t[k],r[i,j])
        assert add(r[i,j],r[k,l])==add(r[0,1],r[2,3])
    X=[prod(brackets(T,r[i,j]) for j in range(4) if j!=i) for i in range(4)]
    assert sum(X)==0
    assert sum(t[i]**2*prod(X[j] for j in range(4) if j!=i) for i in range(4))==0
    print('All determinants, relations and cubic identities verified.')
    d=lambda i,j: h[i]*h[j]+prod(h[k] for k in range(4) if k not in (i,j))
    assert sum(h[0]*h[j]*prod(d(0,k) for k in (1,2,3) if k!=j) for j in (1,2,3))==prod(h)*sum(h)**2
    h[3]=h1+h2+h3
    F=(h[1]+h[2])*(h[0]+h[2])*(h[0]+h[1])
    L=sum(t[i]*h[j]*h[k]*d(i,j)*d(i,k) for i,j,k in ((0,1,2),(1,0,2),(2,0,1)))
    assert L==F*sum(t[i]*h[j]*h[k]*(h[j]+h[k]) for i,j,k in ((0,1,2),(1,0,2),(2,0,1)))
    print('Both clearing of denominator identities verified.')
