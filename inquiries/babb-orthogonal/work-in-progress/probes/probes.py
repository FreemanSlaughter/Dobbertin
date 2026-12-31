"""Exact checks for the small family of three-point identities."""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
import csv

HERE = Path(__file__).resolve().parent
DEGREES = (17, 19, 23, 29, 31, 37, 41, 43, 47)


def factors(m):
    p = 3
    while p*p <= m:
        if m % p == 0:
            yield p
            while m % p == 0:
                m //= p
        p += 2
    if m != 1:
        yield m


def rem(a, b):
    while a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def poly_gcd(a, b):
    while b:
        a, b = b, rem(a, b)
    return a


def xpower(k, f):
    """X^k modulo a monic binary polynomial by binary powering."""
    y = 1
    for bit in bin(k)[2:]:
        y = rem(sum(1 << (i+i) for i in range(y.bit_length())
                    if y >> i & 1) << int(bit), f)
    return y


def primitive(n, f, primes):
    M = (1 << n)-1
    return xpower(M, f) == 1 and all(xpower(M//p, f) != 1 for p in primes)


def one(n, a, b, primes):
    g = (1 << a) + (1 << b) + 1
    f = poly_gcd(g, xpower(1 << n, g) ^ 2)
    if f.bit_length() == n+1 and primitive(n, f, primes):
        return n, a, b, f


def search(n):
    primes = tuple(factors((1 << n)-1))
    for a in range(n, 2*n):
        for b in range(1, a//2+1):
            row = one(n, a, b, primes)
            if row is not None:
                return row
    raise AssertionError(n)

def density(u, z, v):
    return 1-(z*z+(1-z)**2/2+((1-u)**2+u*u)/2+sum(x*x for x in v)/2)/2


def check_constants():
    # Ring and counting constants in the proof.
    assert (4*(2**18))**4 * (2**8)**3 * 32 == 2**109
    assert 13*4+6*3+3 == 73 and 109+1+73 == 183
    assert density(F(9, 200), F(2, 5), [F(1, 32)]*3) > F(3, 5)
    assert density(F(1, 16), F(3, 8), [F(0)]*3) == F(313, 512)
    # exp(0.7)>2 by four terms.
    x = F(7, 10)
    assert 1+x+x*x/2+x**3/6 > 2 and F(1, 140)-F(1, 200) > F(1, 512)
    for n in range(17, 252, 2):
        if any(n % p == 0 for p in range(2, isqrt(n)+1)):
            continue
        s = 1 << (n//2)
        M = (1 << n)-1
        h = s*s
        H = h-1
        T = n-2 if s % n == n-1 else 2-n
        A = (T*T-1)*(T*T-3)//3
        N3 = (h-A)//16
        N2 = h-(h+8*N3+T*T-1)//4
        D3 = n*(N3 % 2)
        D2 = s-(T**3-T)//6-4*D3
        D1 = (T**3-4*T)//3+5*D3
        u, z = F(N3, H), F(H-N2, H)
        v = [F(j, H) for j in (D1, D2, D3)]
        assert A*25 <= 7*h and (n == 17 or 25*n**4 <= 21*h)
        assert 15*n*n <= H and 32*(3*s+n**3+15*n) <= 3*H
        assert F(9, 200) <= u <= F(1, 15)
        assert F(1, 3) <= z <= F(2, 5)
        assert z == F(1, 4)+2*u+F(T*T-4, 4*H)
        assert max(map(abs, v)) <= F(1, 32)
        assert density(u, z, v) >= F(3, 5)
        assert 200*(n*n+2+isqrt(M+1)) < M-1


def check_probes():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check_constants()
    with (HERE / "probes.csv").open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == ["n", "a", "b", "P"]
        rows = [tuple(map(int, row)) for row in reader]
    assert tuple(row[0] for row in rows) == DEGREES
    for row in rows:
        n, a, b, f = row
        M = (1 << n)-1
        assert all(n % j for j in range(2, isqrt(n)+1))
        assert 0 < b < a < 2*n
        assert one(n, a, b, tuple(factors(M))) == row
        assert f & 1 and f.bit_count() % 2
        assert xpower(a, f) ^ xpower(b, f) == 1
        if n <= 19:
            # Independent direct enumeration in a polynomial basis.
            table = [1]
            for _ in range(M):
                y = table[-1] << 1
                table.append(y ^ f if y > M else y)
            assert table[-1] == 1 and len(set(table)) == M
            good = {i for i in range(M) if table[a*i % M] ^ table[b*i % M] == 1}
            assert good == {1 << j for j in range(n)}
            assert len({(x-y) % M for x in good for y in good if x != y}) == n*(n-1)
    print("Nine single-ratio certificates verified through degree 47")


if __name__ == '__main__':
    args = ArgumentParser(description=__doc__)
    args.add_argument("--write", action="store_true", help="print the regenerated CSV")
    if args.parse_args().write:
        print("n,a,b,P")
        for n in DEGREES:
            print(*search(n), sep=",")
    else:
        check_probes()
