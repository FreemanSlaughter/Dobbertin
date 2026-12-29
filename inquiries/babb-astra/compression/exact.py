"""Test every possible denominator on the residual prime grids."""
from functools import cache
from math import comb


@cache
def lower(e):
    # The term of degree e from (1-2z)^(-e) alone.
    return ((6**e * comb(2*e-1, e))**2).bit_length()


@cache
def betti(e, s):
    # Coefficients of (1-z)^(-2s) (1-2z)^(-e) by differentiation.
    last, value = 0, 1
    total = int(e % 2 == 0)
    for j in range(1, e+1):
        num = (3*(j-1)+2*s+2*e)*value - (2*(j-2)+4*s+2*e)*last
        new, rem = divmod(num, j)
        assert rem == 0 and new > 0
        last, value = value, new
        if (e-j) % 2 == 0:
            total += value
    return (total * 3**e) << (2*s)


def possible(n, a, b, c):
    for h in range(1, n):
        if lower(h) > n:
            break
        x, y, z = ((h*r+n//2) % n - n//2 for r in (a,b,c))
        span = max(0,x,y,z) - min(0,x,y,z)
        if lower(h)+4*span > n:
            continue
        if betti(h, span)**2 < 1 << n:
            return False
    return True


def test():
    for e in range(1, 30):
        for s in (3, 5, 11, 31, 107, 983):
            exact = sum(comb(2*s+j-i-1, j-i) * comb(e+i-1, i) * (1 << i)
                        for j in range(e,-1,-2) for i in range(j+1))
            assert betti(e, s) == (3**e * exact) << (2*s)
