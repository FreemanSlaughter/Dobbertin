"""Audit the projected residues and account for all restriction classes.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
from math import gcd, isqrt, prod
import sys
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'projections'))
from fields import irreducible, mod

FACTORS = {40: (257, 4278255361),
           44: (17, 353, 2931542417),
           52: (17, 858001, 308761441),
           58: (5, 107367629, 536903681),
           60: (17, 241, 61681, 4562284561),
           74: (5, 149, 593, 184481113, 231769777)}


def order(m, tail, c):
    q = 1 << m
    N = q+1
    factors = FACTORS[m]
    assert prod(factors) == N and len(set(factors)) == len(factors)
    for p in factors:
        assert 2 < p < (1 << 33) and all(p % a for a in range(2, isqrt(p)+1))
    assert 0 < tail < 1 << (65-m if m<64 else 8) and irreducible(q+tail) and 0 < c < q
    # Directly power the root of U^2 + c U + 1, independently of the trace recursion.
    def mul(a, b):
        z = 0
        while b:
            if b & 1:
                z ^= a
            a <<= 1
            b >>= 1
        return mod(z, q+tail)

    def power(j):
        a,b = 1,0
        for bit in bin(j)[2:]:
            z = mul(b,b)
            a,b = mul(a,a) ^ z, mul(z,c)
            if bit == '1':
                a,b = b, a ^ mul(b,c)
        return a,b

    assert power(q) == (c,1) and power(N) == (1,0)
    assert all(power(N//p) != (1,0) for p in factors)


def orbit(n,d):
    o = {(d<<j) % ((1<<n)-1) for j in range(n)}
    assert len(o) == n
    return o


def standard(n):
    assert not n % 2
    gk = set()
    for k in range(1,n):
        if gcd(k,n) == 1:
            s = 1 << k
            gk |= orbit(n,s+1) | orbit(n,s*s-s+1)
    return gk


def dobbertin(n):
    assert not n % 5
    return orbit(n, ((1<<n)-1)//((1<<(n//5))-1)-2)


def read_row(m,lines,label):
    head,values = next(lines).split(' : ')
    tag,*counts = head.split()
    assert tag == label and len(counts) == len(FACTORS[m])
    length = 0
    for triple,h in zip(counts,reversed(FACTORS[m])):
        p,local,total = map(int,triple.split('/'))
        assert p == h and 1 <= local <= h//2
        assert (total == local if not length else 0 < total <= 2*length*local)
        length = total
    values = list(map(int,values.split()))
    assert length == len(values) and values == sorted(set(values))
    return values


def audit(m):
    q = 1 << m
    M,N = q-1,q+1
    lines = iter((HERE / f'{m}.log').read_text().splitlines())
    a,b,c = next(lines).split()
    assert a == f'm={m}' and b.startswith('tail=') and c.startswith('generator=')
    order(m, int(b[5:]), int(c[10:]))
    base,lifts = set(),set()
    rows = 0
    for k in range(1,m//2,2):
        if gcd(k,m) != 1:
            continue
        s = 1 << k
        # All Gold restrictions corollary in Report II, up to output rotation.
        g = orbit(m,s+1)
        assert not base & g
        base |= g
        gold = [s+1, q+s] + ([5-2*q] if k == 1 else [])
        for d in gold:
            u = orbit(2*m,d)
            assert d % M in g and not lifts & u
            lifts |= u
        if k == 1:
            continue
        rows += 1
        e = s*s-s+1
        u = orbit(m,e)
        assert not base & u
        base |= u
        values = read_row(m,lines,f'k={k}')
        assert values == [e,s*s+s+1]
        for t in values:
            d = e + M*((e-t)*pow(2,-1,N) % N)
            assert 0 < t <= N//2 and d % M == e and d % N == t
            assert gcd(d,M*N) == 3
            u = orbit(2*m,d)
            assert not lifts & u
            lifts |= u
    assert base == standard(m) and lifts == standard(2*m)
    if m % 5 == 0:
        a,b = dobbertin(m),dobbertin(2*m)
        assert not a & base and not b & lifts
        assert {d % M for d in b} == a
        if m == 40:
            assert next(lines,None) is None
            path = HERE.parent / 'dobbertin-lifts' / '40.txt'
            lines = iter(path.read_text().splitlines())
            assert next(lines) == 'm=40 tail=57 generator=7'
            order(m,57,7)
        t, = read_row(m,lines,'D1' if m==40 else 'Dobbertin')
        e = M//((1<<(m//5))-1)-2
        d = e + M*((e-t)*pow(2,-1,N) % N)
        assert 0 < t <= N//2 and d % M == e and d % N == t
        assert gcd(d,M*N) == 3 and orbit(2*m,d) == b
        base |= a
        lifts |= b
    assert next(lines,None) is None
    print(m,2*m,len(base)//m,rows,2*rows,len(lifts)//(2*m),len(lifts))


if __name__ == '__main__':
    if not __debug__:
        raise ValueError("Enable assertions")
    print("base degree restrictions K_rows K_survivors classes exponents")
    for m in map(int,sys.argv[1:]) if len(sys.argv)>1 else FACTORS:
        audit(m)
