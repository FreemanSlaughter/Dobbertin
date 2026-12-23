"""Exact arithmetic for the six-length comparison, n >= 4096."""
from fractions import Fraction as F
from math import gcd, prod

N = 4096
# d, L, f, c, target error, number of covering intervals
ROWS = [(2, 32, 32, 22, F(1,10**6),14),
        (3, 64, 32, 16, F(2,10**5),57),
        (4,112, 18, 10, F(16,1000),144),
        (5,160, 12,  1, F(17),268)]

def cover(d,L,f,c):
    intervals = []
    assert N >= 2*f*L and f>=7
    for ell in range(1,L+1):
        H = 2 if (d,ell)==(5,11) else max(1,ell-2*d)
        radius = F(0)
        for j in (3,7):
            x = F(1,2**j)
            a,b = (32,[39,58,77,96][d-2]) if j==3 else (26,[33,49,65,81][d-2])
            assert (3/(1-2*x))**16 <= 2**a
            assert (2/(1-x))**(16*d) <= 2**b
            margin = F(H,2*ell)-(F((a+b)*ell,16)+c+1+j*H)/N
            radius = max(radius,min(F(1,ell**2),margin*16/(b*ell)))
        if radius:
            for k in range(ell//2+1):
                if gcd(k,ell)==1:
                    u = F(k,ell)
                    intervals.append((u-radius,u+radius))
    intervals.sort()
    x = F(0)
    i = count = 0
    while x <= F(1,2):
        y = x
        while i<len(intervals) and intervals[i][0]<x:
            y = max(y,intervals[i][1])
            i += 1
        assert y>x
        x = y
        count += 1
    return count

def polynomials(d,z):
    D = prod(1+(2**j)*z for j in range(1,d+1))
    return D,(D-1-(2**(d+1)-2)*z)/(z*z)

def endpoint():
    D,Dstar = polynomials(5,F(1,128))
    assert 64+128+Dstar < 2**11
    assert 7+2**55*3**11*4**6*F(4,3)**55*2**11 < 2**119
    mass = sum(F(2**(11*j),2**35)*65**(10-j) for j in range(11))
    assert mass < 2**79
    assert 2**119 + (1+polynomials(5,F(1))[0])*mass < 2**120
    assert N >= 2*11*186

def check():
    endpoint()
    eps = {}
    for d,L,f,c,err,steps in ROWS:
        assert cover(d,L,f,c)==steps
        z = F(1,2**f)
        D,Dstar = polynomials(d,z)
        assert 0 < z*Dstar < 1
        high = D*(1+2**(d+1)*z)**L/(1-z*Dstar)-1
        assert high+F(1,2**c)+F(1,2**66) < err
        eps[d] = err
        print(d,steps,"intervals cover [0,1/2], moment error <",err)
    terms = {i:F(1,2**i*prod(2**j-1 for j in range(1,i+1))) for i in range(1,6)}
    assert terms[4]-terms[5] == F(61,312480)
    assert terms[1]-terms[2]+terms[3] == F(71,168)
    cost = sum(eps[i]*terms[i]*(2 if i<=3 else 1) for i in range(2,6))
    gap = terms[4]-terms[5]-cost
    assert gap > F(1,8000)
    print("Rank gap at least",gap,"> 1/8000")
    pairs = {(ell,r) for ell in range(1,5) for r in range(-4,5)
             if r and r!=ell and gcd(ell,r)==1 and
             max(ell,r)-min(0,r)==4}
    assert pairs == {(1,4),(1,-3),(3,4),(3,-1),(4,1),(4,3)}
    print("Primitive width-four pairs:",sorted(pairs))

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    check()
