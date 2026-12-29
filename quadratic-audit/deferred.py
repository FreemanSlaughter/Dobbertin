"""A short certificate for the b=3, m=2, W=4 ratio in unitrepeat.tex.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations
from math import gcd, prod

from signed_fibres import irreducible, poly_mul, poly_divmod

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def power(x, n, mod):
    v = 1
    while n:
        if n & 1:
            v = poly_divmod(poly_mul(v, x), mod)[1]
        x = poly_divmod(poly_mul(x, x), mod)[1]
        n >>= 1
    return v


def verify():
    a,b,c,d = 3,4,3,1
    rows = [(a,b),(2*b,a),(c,d),(2*d,c)]

    def minor(indices):
        (x,y), (z,w) = [rows[i] for i in indices]
        return abs(x*w-y*z)

    pairs = list(combinations(range(4),2))
    assert gcd(*(minor(s) for s in pairs)) == 1
    bound = sum(minor(s)*minor(set(range(4))-set(s)) for s in pairs)//2
    assert bound == 324
    witnesses = [
        (11,5,1837,22,60),
        (13,27,2505,48,374),
        (17,9,113005,336,1186),
    ]
    primes = set()
    for n, tail, e, x, y in witnesses:
        assert n > 2 and all(n%p for p in range(2,n))
        primes.add(n)
        M, r = (1 << n)-1, 1 << ((n+1)//2)
        assert gcd(c+d*r, M) == 1
        assert e == ((a+b*r)*pow(c+d*r,-1,M))%M
        f = (1 << n) | tail
        assert irreducible(f)
        args = [x, x^1, y, y^1]
        assert len(set(args)) == 4 and all(0 < z <= M for z in args)
        u,v,w,z = [power(i,e,f) for i in args]
        assert u^v == w^z
        slopes = [power(i,e-1,f) for i in args]
        assert len(set(slopes)) == 4
        print(n, tail, e, x, y, 'common derivative', u^v, 'slopes', slopes)
    assert prod(primes) > bound
    print('Prime product', prod(primes), 'unordered degree at most', bound)


if __name__ == '__main__':
    verify()
