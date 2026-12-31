"""Exact rational replacement for the exceptional (a,k)=(4,7) at index 19.

No numerical logarithm or root appears in this certificate.  The proof is
in radii.md.  This checks the new bound and the remaining finite indices.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import factorial, prod, ceil

if not __debug__:
    raise SystemExit('Run with assertions enabled.')


def coefficients():
    h = {k: factorial(sum(k))//prod(factorial(j) for j in k)
         for k in product(range(3), repeat=4) if sum(k)}
    square = Counter()
    for k, a in h.items():
        for l, b in h.items():
            square[tuple(i+j for i, j in zip(k,l))] += a*b
    assert len(h) == 80 and len(square) == 620
    return dict(square)


def product_bound():
    """P = product(S_i) / product(r_i)^8; cost is (log_2 P)/2."""
    coeff = coefficients()
    den = 1000
    radii = (107, 109, 109, 132)
    numer = 1
    row_sums = []
    for i in range(4):
        # Slot offsets are exactly (0,0,4,7), with distinct second labels.
        args = tuple((1 << ((i+j)//4))*radii[(i+j)%4] for j in (0,0,4,7))
        row = sum(v*v*prod(a**(2*k) for a,k in zip(args,idx)) *
                  den**(32-2*sum(idx)) for idx,v in coeff.items())
        assert row > 0
        row_sums.append(row)
        numer *= row
    denominator = den**96 * prod(r**8 for r in radii)
    P = F(numer, denominator)
    assert P > 1
    # cost < 4821/100, equivalently P^50 < 2^4821.
    assert P.numerator**50 < (1 << 4821)*P.denominator**50
    print('Independent radii certify the cost at (4,7) is below 4821/100.')
    print('Radii numerators', radii, 'denominator', den)
    return F(4821,100)


def direct_remaining(bound):
    p=19
    for a,k in ((1,-10),(2,-8),(3,-6),(4,8)):
        assert k%a == 0
        q=1 << (abs(k)//a)
        base = 3+q if k>0 else 4*q
        # a*(1/p+4log2(base)) < bound.
        exponent=(bound/a-F(1,p))/4
        assert base**exponent.denominator < (1 << exponent.numerator)
    print('The four direct degree-one comparisons retain the smaller bound.')


def ascent(bound):
    # Existing H=700p^2 and all other index bounds remain unchanged.
    assert bound*19 > 700
    threshold = ceil(bound*19**4)
    maxima = []
    for r in range(3,99,2):
        p=next(j for j in range(3,r+1,2) if r%j==0)
        if p<=5: H=30000
        elif p<=17: H=max(700*p*p,56*p**3)
        elif p==19:H=bound*p**3
        else:H=p*(500 if p<=41 else 180)
        maxima.append((r*H,r,p))
        assert r*H < threshold
    assert max(maxima) == (bound*19**4,19,19)
    # The same 98-multiplier cover uses arc span strictly below 249/1000.
    assert F(151*98,16*threshold)+F(996,1000)<1
    print('Conditional all-degree cutoff',threshold)
    print('Largest ascent bound', max(maxima))
    return threshold



def upper_exp(x):
    """Dyadic upper bound on 2^x by integer powers, with x rational."""
    x=F(x)
    assert x>=0
    scale=1<<40
    target=1 << (40*x.denominator+x.numerator)
    lo,hi=0,scale<<ceil(x)
    while lo+1<hi:
        mid=(lo+hi)//2
        if mid**x.denominator<target:lo=mid
        else:hi=mid
    assert lo**x.denominator<target<=hi**x.denominator
    return F(hi,scale)


def below(base,exponent):
    exponent=F(exponent)
    assert exponent>0
    return base**exponent.denominator < (1 << exponent.numerator)


def entries(s):
    q=upper_exp(abs(s))
    return (1,1,2,q) if s>0 else (1,q,q,2*q)


def basic(a,k,bound):
    return below(sum(entries(F(k,a))), (F(bound,a)-F(23,16))/4)


def wide(a,k,x,y):
    return 700*(y-x)>(abs(k)+a*x)*(abs(k)+a*y)


def moment(q,tau):
    total=F(0)
    for k,v in coefficients().items():
        j=sum(k)-4
        mu=F(1) if j==0 else F(500,693*j)*(F(2)**j-F(2)**(-j))
        assert mu>0
        total+=v*v*mu*tau**(2*sum(k)-8)*prod(r**(2*i) for r,i in zip(q,k))
    return total


def finite_slopes(bound):
    intervals=[(F(x),F(y)) for x,y in ((F(1,4),F(1,2)),(F(1,2),1),
                                    (1,2),(2,3),(3,4),(4,5),(6,8))]
    remain=set()
    for a in range(1,5):
        for k in range(-12,13):
            if not k:continue
            if basic(a,k,bound):continue
            sign=1 if k<0 else -1
            if any(wide(a,k,x,y) and all(basic(1,sign*s,abs(k)+a*s)
                                         for s in (x,y)) for x,y in intervals):
                continue
            remain.add((a,k))
    assert remain == {(1,-10),(2,-9),(2,-8),(3,-6),(3,-5),(3,10),
                      (4,5),(4,6),(4,7),(4,8),(4,9)}
    direct_remaining(bound)
    for a,k,j in ((3,-5,6),(3,10,8),(4,5,12),(4,6,12)):
        assert k%a
        assert below(moment(entries(F(k,a)),F(j,100)),2*bound/a)
    assert wide(2,-9,F(3,2),F(2))
    for s in (F(3,2),F(2)):
        assert below(moment(entries(s),F(1,10)),2*(9+2*s))
    assert wide(4,9,F(8),F(16))
    assert F(1,19)+8 < 9
    assert moment((F(1,256),F(1),F(1),F(2)),F(1,5)) < (1<<18)
    print('All 96 signed slopes pass, including 11 exceptions to the first tests.')


def grid_and_order(bound):
    p=19
    m=bound*p**3
    alpha=m/p
    assert m>40*p**3 and m>=700*p*p and m>63*p
    for g in range(1,5*p+1):
        if g<=4:assert m>8*p*g*g
        elif g%p==0:assert g%(p*p) and m>8*p*p*g
        else:assert m>8*p*g
    assert F(11,13)+F(104,700)<1 and 396<700
    assert 11*p*17+4*m/9<m
    assert 9*p < m/5
    for d in range(18,9*p+1):
        assert 5*d<2*alpha
        assert p*d/2<m/5
    delta=F(9,2*alpha)
    w1=F(4,p)+F(1,36)+F(1,9*p)
    w2=max(F(1,p),F(1,2*p)+F(1,18)+F(1,9*p))+delta
    assert F(151,16)*delta+4*max(w1,w2)<1
    print('Index-19 order and grid estimates pass at the smaller threshold.')
if __name__ == '__main__':
    bound=product_bound()
    finite_slopes(bound)
    grid_and_order(bound)
    ascent(bound)
