"""Arithmetic and local checks for the note. Python 3.10 or later."""
from math import gcd, isqrt, prod
from fractions import Fraction

if not __debug__:
    raise SystemExit("Run without -O.")


def field(n, low):
    # For prime n it is enough that the polynomial divide X^(2^n)+X
    # and have no root in F_2. All remaining factors have degree n.
    assert n > 1 and all(n % j for j in range(2, isqrt(n)+1))
    f = (1 << n) | low
    assert low < (1 << n) and low & 1 and f.bit_count() & 1

    def multiply(a, b):
        z = 0
        while a:
            i = a.bit_length()-1
            z ^= b << i
            a ^= 1 << i
        while z.bit_length() > n:
            z ^= f << (z.bit_length()-1-n)
        return z

    def power(a, e):
        z = 1
        assert e >= 0
        for bit in bin(e)[2:]:
            z = multiply(z, z)
            if bit == '1':
                z = multiply(z, a)
        return z

    assert power(2, 1 << n) == 2
    return multiply, power


def parameters(u, j, q, r):
    U, T, e = 1 << u, 1 << j, 1 << (2*j+1)
    g = gcd(u, 2*j+1)
    assert g > 1 and q > 0 and q % 2 == 1
    assert ((e-1)//((1 << g)-1)) % gcd(q,e-1) == 0
    assert r and (r & -r) == U
    L = 1-Fraction(r*(e-1),q)
    assert L.numerator % 2 and L != 1
    assert gcd(U+1, e-1) == 1 and U+1 > 4
    return U, T, e, L


def graph(U, T):
    # Traverse the union of the row and column sets in the stabilizer proof.
    l = U+1
    lines = {}
    for x in range(l):
        for y in range(l):
            if (x - T*y) % l:
                lines.setdefault(('row', y), []).append((x, y))
            if (y - 2*T*x) % l:
                lines.setdefault(('col', x), []).append((x, y))
    assert len(lines) == 2*l and all(len(row)==l-1 for row in lines.values())
    seen = {(1, 0)}
    while True:
        size = len(seen)
        for row in lines.values():
            if not seen.isdisjoint(row):
                seen.update(row)
        if size == len(seen):
            break
    assert len(seen) == l*l-1 and (0, 0) not in seen


mul, fp = field(3, 3)


def normalized_power(z, weight, exponent, cutoff):
    """Coefficients of (1 + z H^weight)^exponent through cutoff in F_8."""
    # Binary submasks also work for negative exponents in the truncated ring.
    return [(i*weight, fp(z, i)) for i in range(cutoff//weight+1)
            if i & exponent == i]


def local_series(z, X, Y, T, wx, wy, U, q, r):
    # X,Y here are slopes. Substitute x=X H^wx, y=Y H^wy and compute
    # the normalized sum using powers of the two unit factors separately.
    cutoff = (U+1)*wx
    modulus = 1 << cutoff.bit_length()
    alpha = (-r * pow(q, -1, modulus)) % modulus
    coeff = [1]+[0]*cutoff
    for b in (z, z^1):
        inv = fp(b, 6)
        p = normalized_power(mul(X, inv), wx, 1-alpha, cutoff)
        s = normalized_power(mul(fp(Y,T), inv), T*wy, alpha, cutoff)
        for i, f in p:
            for j, h in s:
                if i+j <= cutoff:
                    coeff[i+j] ^= mul(b, mul(f,h))
    c = fp(mul(z,z^1), 6)
    assert wx <= T*wy
    v = X ^ (fp(Y,T) if wx == T*wy else 0)
    assert not any(coeff[:-1])
    assert coeff[-1] == mul(c, mul(X, fp(v,U)))


def local_checks():
    count = 0
    for u, j, q, r in [(3,1,1,-8), (3,4,73,-8), (6,4,73,-192), (3,4,73,24), (3,1,3,-8)]:
        U, T, e, L = parameters(u,j,q,r)
        graph(U,T)
        assert e == 2*T*T and gcd(u,2*j+1) == 3
        for a in range(2,8):
            b = fp(a,2*T)
            assert fp(a,U) == a and fp(b,T) == a
            # The sampled q are units on F_8, so take both raw lifts here.
            for z in (a,a^1,b,b^1):
                v = fp(z, pow(q,-1,7))
                assert fp(v,q) == z and fp(v,e) == v
                assert fp(v,int(q*L) % 7) == z
            for wx, wy in ((1,1), (T,1), (1,2*T)):
                for X in range(8):
                    for Y in range(8):
                        local_series(a,X,Y,T,wx,wy,U,q,r)
                        local_series(b,Y,X,2*T,wy,wx,U,q,r)
                        count += 2
    print("Weighted series comparisons", count)


def example():
    U, T, e, L = parameters(6,4,73,-192)
    assert (U,T,e,L) == (64,16,512,1345)
    # Multiplication in Z[sqrt(2)] verifies a common factor and primitivity.
    def product(x,y):
        a,b = x
        c,d = y
        return a*c+2*b*d, a*d+b*c

    P, Q, W = (-183,382), (9,-2), (9,2)
    assert product(P,W)==(-119,3072) and product(Q,W)==(73,0)
    a,b = P
    c,d = Q
    A,C,E,D = a*a-2*b*b,c*c-2*d*d,a*c-2*b*d,a*d-b*c
    assert gcd(A,C,E,D)==1 and (C,E,D)==(73,-119,-3072)
    assert (E*E+2*D*D-1)//2 == 9444264
    # Degree, modulus tail, exponent, first inputs of the two pairs.
    rows = [(11,5,897,26,38), (13,27,7629,104,106),
            (17,9,8976,88,700), (19,39,287279,1208,1468),
            (23,33,976754,252,9958), (29,5,67568512,9330,22476)]
    witnesses(P,Q,(-119,3072,73),rows,30808063,9444264)


def fractional_example():
    _,_,_,L = parameters(3,1,3,-8)
    assert L == Fraction(59,3)
    rows = [(11,5,1022,86,182), (13,27,681,262,290), (17,9,2729,1702,1896)]
    witnesses((-5,16),(3,0),(-5,16,3),rows,2431,2416)


def witnesses(P, Q, raw, rows, target_product, bound):
    a,b = P
    c,d = Q
    f,g,h = raw
    A,C,E,D = a*a-2*b*b,c*c-2*d*d,a*c-2*b*d,a*d-b*c
    assert gcd(A,C,E,D)==1 and (E*E+2*D*D-1)//2 == bound
    assert a < 0 < b and 2*b*b > a*a and c > 0 and C > 0
    degrees = set()
    for n,tail,dn,x,y in rows:
        _, power = field(n,tail)
        M = (1 << n)-1
        rho = 1 << ((n+1)//2)
        assert 0 < dn <= M and gcd(c+d*rho,M)==1 and gcd(h,M)==1
        assert (dn*(c+d*rho)-a-b*rho) % M == 0
        assert (dn*h-f-g*rho) % M == 0
        points = (x,x^1,y,y^1)
        assert len(set(points))==4 and 0 < min(points) <= max(points) <= M
        i,j,k,l = (power(v,dn) for v in points)
        assert i^j^k^l == 0
        assert len({power(v,dn-1) for v in points}) > 1
        degrees.add(n)
    assert prod(degrees)==target_product > bound
    print("Regular collisions", len(degrees), "prime product", prod(degrees))


if __name__ == '__main__':
    local_checks()
    example()
    fractional_example()
