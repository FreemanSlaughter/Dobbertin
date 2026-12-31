"""Independent signed-fraction checks. Standard library, no compiled search."""

import csv
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import comb, factorial, gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled (no -O)")


def mod(a, p):
    while a.bit_length() >= p.bit_length():
        a ^= p << (a.bit_length() - p.bit_length())
    return a


def pgcd(a, b):
    while b:
        a, b = b, mod(a, b)
    return a


def multiply(a, b, p):
    c = 0
    while b:
        bit = b & -b
        c ^= a << (bit.bit_length() - 1)
        b ^= bit
    return mod(c, p)


@cache
def field(n, tail):
    assert 2 <= n <= 48 and 0 < tail < (1 << n)
    p = (1 << n) | tail
    x = 2
    for i in range(1, n + 1):
        x = multiply(x, x, p)
        # Include every possible degree of a proper irreducible factor <= n/2.
        if 2*i <= n:
            assert pgcd(p, x ^ 2) == 1, (n, tail, i)
    assert x == 2
    return p


def power(x, exponent, p):
    z = 1
    for bit in bin(exponent)[2:]:
        z = multiply(z, z, p)
        if bit == '1':
            z = multiply(z, x, p)
    return z


def delta(x, d, p):
    return power(x, d, p) ^ power(x ^ 1, d, p)


def prime(n):
    return n >= 2 and all(n % i for i in range(2, n))


def families():
    for b in range(1, 30, 2):
        for a in range(b + 2, 128 if b == 1 else 32, 2):
            if gcd(a, b) != 1:
                continue
            if b == 1:
                if (a + 1).bit_count() != 1:
                    yield -a, b
            else:
                yield -a, b
                yield a, b


def group_tests(a, b):
    A, B = (a - 1) // 2, (b - 1) // 2
    assert gcd(a, b) == 1 and a > b and b % 2 == a % 2 == 1
    # Negative sign. An intermediate degree meeting the displayed
    # zero-fiber identity must be full.
    N, h = a*b, (a+b)//2
    assert h + A*b + B*a == N and gcd(2*h, N) == 1
    for i in range(B + 1):
        for j in range(A + 1):
            D = h + a*i + b*j
            assert N % D or D == N
    if a+1 != 1 << ((a+1).bit_length()-1) or b > 1:
        assert 2 <= h <= N-2 and N >= 2*h-1
        assert N > 2*h-1 or (N+1).bit_count() != 1
    if b == 1:
        return
    # Positive sign. A full list of possible proper inner degrees.
    N, h = b*A, A-B
    assert N == h + a*B and gcd(2*h, a*b) == 1
    for i in range(1, B):
        assert N % (h + i*a)
    for D in range(1, h+1):
        if h % D or N % D:
            continue
        assert gcd(A, B) % D == 0 and gcd(a*b, D) == 1
        if h == D > 1:
            pi = 2*h & -(2*h)
            assert b >= 2*h+1 and (pi == 2*h or pi+1 < b)
            continue
        L, c = N//D, (h//D if h > 1 else b)
        assert L >= 2*c and 2 <= c <= L-2
        if h > 1:
            assert L-2*c >= F(2*(b-2)*A, b-1)+2


def centralizer():
    # The extremal allowed size is c=2k-2. The gaps only grow with c.
    for k in range(3, 10001):
        for c in range(2*k-2, 2*k+4):
            L, w = 2*c-1, c-1
            assert L >= 4*k-5 and w > 2*k-4 and w >= k
            assert c < L-k+1 < 2*c
            assert 2*(w-k+2) > w
            assert 2*(c-k+2) > c
            if c & (c-1):
                assert 3*(c & -c) <= c
    print("Long-list thresholds and centralizer bounds checked.")


def constants():
    assert F(1, 3) + (F(2, 5)+F(8, 3))/64 + F(21, 5*64**2*5**3) < F(383, 1000)
    assert F(1, 16) - (F(1, 5)+2)/64 - F(21, 10*64**2*5**3) > F(1, 40)
    r = 64*5**3
    assert r*r > 2**17 and F(5, 12)-F(110*r+1, 12*r*r) > F(39, 100)
    for N in range(5, 1001):
        assert 20*N**4 > 4*(4*N+1)*N**2
        for D in range(1, N // 3 + 1):
            if N % D:
                continue
            m = [2*N, 2*N*2*(N-D), 2*N*2*(N-D)*2*(N-2*D)]
            g = [0]
            for j in (2, 3):
                dj = 2*(N-(j-1)*D)
                g.append(dj*g[-1] + (dj-1)*(m[j-1]//(2*N)-1))
                assert g[-1] <= (j-1)*m[j-1]
            assert g[1] < 4*N*N and g[2] < 16*N**3
            assert m[1] < 4*N*N
    for n in range(101):
        assert n % 2 <= n-2*comb(n,2)+4*comb(n,3)
        assert (n == 2) >= comb(n,2)-3*comb(n,3)
    for a in (5, 9, 17, 33, 65):
        # Factorial moments, binomial inversion and both exact main terms.
        c = [1]*a + [2]
        m = [F(c[j], 2**j * factorial(j)) for j in range(a+1)]
        p = [sum((-1)**(j-t)*comb(j,t)*m[j] for j in range(t,a+1))
             for t in range(a+1)]
        assert min(p) >= 0 and sum(p) == 1
        w = sum(F((-1)**(j+1)*c[j], 2*factorial(j)) for j in range(1,a+1))
        assert w == sum(p[1::2])
        assert p[2] == sum(F((-1)**j*c[j+2], 8*2**j*factorial(j)) for j in range(a-1))
        if a == 5:
            assert w == F(77,240)
    for b in range(1, 32, 2):
        for a in range(b+2, 130, 2):
            if gcd(a,b) == 1:
                group_tests(a,b)
    print("Index arithmetic, genus bounds, rank and double-fiber constants checked.")


def ratio_tests():
    # Compare the rational formulas with original derivatives, independently of the
    # witness list, at all pairs in degrees 5, 6 and 7.
    for n, tail in ((5, 5), (6, 3), (7, 3)):
        p = field(n, tail)
        M = (1 << n)-1
        for a, b in families():
            if abs(a) > 17 or gcd(b, M) > 1:
                continue
            d = (a * pow(b, -1, M) - 1) % M + 1
            images = {0,1}
            for u in range(2, M, 2):
                y = multiply(u, u^1, p)
                ga, gb = delta(u,abs(a),p), delta(u,b,p)
                x = multiply(power(u,b,p), power(gb,M-1,p),p)
                assert x not in images and (x^1) not in images
                images.update([x,x^1])
                lhs = power(delta(x,d,p),b,p)
                if a > 0:
                    assert multiply(lhs,power(gb,a,p),p) == power(ga,b,p)
                else:
                    assert multiply(lhs,power(y,-a*b,p),p) == multiply(
                        power(ga,b,p),power(gb,-a,p),p)
            assert len(images) == M+1
    print("Rational model cross-checked by exhaustive pair evaluation in 3 fields.")


def jobs():
    for a, b in families():
        N = -a*b if a < 0 else (a-1)//2*b
        first = (100*N**4-1).bit_length()
        assert 2**(first-1) < 100*N**4 <= 2**first
        assert 2**first > abs(a)
        for n in range(2, first):
            if (b == 1 or prime(n)) and gcd(b,2**n-1) == 1:
                yield a,b,n


def check_rows(path):
    counts = Counter()
    dimensions = Counter()
    top = set()
    last = Counter()
    with path.open(encoding="ascii", newline="") as src:
        data = csv.reader(src)
        assert next(data) == "a,b,n,tail,result,x,y".split(",")
        for a,b,n in jobs():
            aa,bb,nn,tail,result,x,y = next(data)
            assert (int(aa),int(bb),int(nn)) == (a,b,n)
            p = field(n,int(tail))
            M = 2**n-1
            d = (a*pow(b,-1,M)-1)%M+1
            assert (b*d-a)%M == 0
            kind = 0 if b == 1 else (-1 if a < 0 else 1)
            counts[kind,result] += 1
            last[kind] = max(n, last[kind])
            if result == "apn":
                assert not x and not y and n <= 20
                values = {delta(z,d,p) for z in range(0,2**n,2)}
                assert len(values) == 2**(n-1), (a,b,n)
                dimensions[kind,n] += 1
                if n >= 13:
                    top.add((a,b,n))
            else:
                assert result == "collision"
                x,y = int(x),int(y)
                assert 0 <= x <= M and 0 <= y <= M and (x^y) > 1
                assert delta(x,d,p) == delta(y,d,p), (a,b,n)
        assert next(data,None) is None
    assert counts == {(0,"apn"):167, (0,"collision"):1447,
                      (-1,"apn"):184, (-1,"collision"):847,
                      (1,"apn"):178, (1,"collision"):749}
    assert last == {0:34, -1:43, 1:41}
    assert top == {(a,b,13) for a,b in ((-125,1),(-31,7),(-31,15),(17,3),(17,9))}
    assert Counter(0 if b == 1 else (-1 if a < 0 else 1)
                   for a,b in families()) == {0:57, -1:91, 1:91}
    print("Verified finite rows", dict(sorted(counts.items())))
    print("Largest APN degrees", {k:max(n for t,n in dimensions if k==t) for k in (0,-1,1)})
    print("APN count by degree", dict(sorted(dimensions.items())))


if __name__ == "__main__":
    constants()
    centralizer()
    ratio_tests()
    check_rows(Path(__file__).with_name("certificates.csv"))
