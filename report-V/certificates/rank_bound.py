"""Exact proof arithmetic for the uniform six-length comparison."""
from fractions import Fraction as F
from math import gcd, prod


def cover(n=12000):
    intervals = []
    for ell in range(1,241):
        H = max(1,ell-10)
        radius = min(F(1,ell**2), (F(H,2*ell)-F(12*ell+16,n))/(8*ell))
        if radius <= 0:
            continue
        for k in range(ell//2+1):
            if gcd(k,ell)==1:
                u = F(k,ell)
                intervals.append((u-radius,u+radius))
    intervals.sort()
    # At each step take the furthest reachable right endpoint.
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
    print(count, "open intervals cover [0,1/2] at n=12000")


def bounds():
    z = F(1,2**25)
    assert 2*240*25 <= 12000
    D = prod(1+(2**j)*z for j in range(1,6))
    Dstar = (D-1-62*z)/(z*z)
    assert 0 < z*Dstar < 1
    err = D*(1+64*z)**240/(1-z*Dstar)-1+F(1,2**16)
    eps = F(52,100000)
    assert err < eps
    terms = [F(1,2**i*prod(2**j-1 for j in range(1,i+1))) for i in range(1,6)]
    assert terms[3]-terms[4] == F(61,312480)
    assert terms[0]-terms[1]+terms[2] == F(71,168)
    gap = terms[3]-terms[4]-2*eps*sum(terms[1:])
    assert gap > F(1,10000)
    print("Moment error < 0.00052. Rank gap at least",gap,"> 1/10000")
    pairs = {(ell,r) for ell in range(1,5) for r in range(-4,5)
             if r and r!=ell and gcd(ell,r)==1 and
             max(ell,r)-min(0,r)==4}
    assert pairs == {(1,4),(1,-3),(3,4),(3,-1),(4,1),(4,3)}
    print("Primitive width-four pairs:",sorted(pairs))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    cover()
    bounds()
