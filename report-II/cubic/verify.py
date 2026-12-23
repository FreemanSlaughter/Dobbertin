"""Independent direct verification of the cubic exclusion witnesses, Python 3.10+."""
import csv
import math
import sys
from pathlib import Path

from fields import irreducible, square

def require(ok, *context):
    if not ok:
        raise ValueError(context)

def check(row):
    n, p, reps, parity, norm, fano, known, excluded, unresolved, _, _ = row
    require(irreducible(p, n), "reducible modulus", n)
    q = 1 << n
    mask = q - 1
    terms = [i for i in range(p.bit_length()) if p >> i & 1]
    def reduce_poly(t):
        while t >= q:
            h = t >> n
            t &= mask
            for i in terms:
                t ^= h << i
        return t

    def multiples(u, v, w, z):
        a = [0, u, v, u^v]
        b = a + [y^w for y in a]
        return b + [y^z for y in b]

    def mul(a, b):
        # Carryless multiplication in base X^4.
        tab = multiples(a, a << 1, a << 2, a << 3)
        c = 0
        for k in range(0, b.bit_length(), 4):
            c ^= tab[(b >> k) & 15] << k
        return reduce_poly(c)

    # Nibble tables for z -> z^(2^i).
    P = []
    powers = [1 << i for i in range(n)] + [0, 0, 0]
    for i in range(n):
        P.append([multiples(*powers[k:k+4]) for k in range(0, n, 4)])
        powers = [reduce_poly(square(x)) for x in powers]

    def frobenius(z, i):
        result = 0
        for tab in P[i]:
            result ^= tab[z & 15]
            z >>= 4
        return result

    def f(z, i, j):
        return mul(mul(z, frobenius(z, i)), frobenius(z, j))

    # List the least exponent per Frobenius orbit using rotations of actual integers.
    def least(d, i, j):
        return d == min(d, ((d >> i) | (d << (n-i))) & mask,
                        ((d >> j) | (d << (n-j))) & mask)

    counts = [0] * 6
    width = (n + 7)//8
    data = Path(f'witnesses/{n:03d}.bin').read_bytes()
    pos = 0
    for j in range(2, n):
        for i in range(1, j):
            d = 1 + (1 << i) + (1 << j)
            if not least(d, i, j):
                continue
            counts[0] += 1
            if n%2 == 0 and d%3 != 0:
                counts[1] += 1
                continue
            if n%3 == 0 and d == (q - 1)//((1 << (n//3)) - 1):
                counts[2] += 1
                continue
            g = math.gcd(n,i,j)
            if g >= 3 and n == 7*g and (i//g, j//g) in [(1,3), (2,3)]:
                counts[3] += 1
                continue
            if n%2 and d in (13, 3 + (1 << (n//2))):
                counts[4] += 1
                continue
            counts[5] += 1
            a = int.from_bytes(data[pos:pos+width], 'little')
            x = int.from_bytes(data[pos+width:pos+2*width], 'little')
            pos += 2*width
            require(1 < a < q and x < q and pos <= len(data), 'bad witness', n, i, j)
            y = x ^ a
            require(f(x,i,j)^f(x^1,i,j) == f(y,i,j)^f(y^1,i,j), 'no collision', n,i,j)
    require(pos == len(data), 'unexpected bytes', n)
    require(counts == [reps, parity, norm, fano, known, excluded] and unresolved == 0,
            'wrong counts', n, counts, row)
    return counts

if __name__ == '__main__':
    lo, hi = (7, 256) if len(sys.argv) == 1 else map(int, sys.argv[1:])
    require(7 <= lo <= hi <= 256, 'range outside 7..256')
    with open('counts.csv') as src:
        rows = list(csv.reader(src))[1:]
    rows = [list(map(int, row)) for row in rows if lo <= int(row[0]) <= hi]
    require([row[0] for row in rows] == list(range(lo,hi+1)), 'missing dimensions')
    total = [0]*6
    for row in rows:
        counts = check(row)
        total = [x+y for x,y in zip(total, counts)]
        if row[0] % 16 == 0:
            print('verified through n =', row[0], flush=True)
    print('verified n =',lo,'through',hi)
    print('representatives, parity, norm, Fano, standard, direct witnesses')
    print(*total)
