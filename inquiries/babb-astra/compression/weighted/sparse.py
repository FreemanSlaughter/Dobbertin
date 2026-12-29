"""A dyadic upper bound on the mixed volumes in the three-position test."""
from collections import Counter
from functools import cache
from itertools import product
from math import comb, gcd
from pathlib import Path
import csv

if not __debug__:
    raise SystemExit("Enable assertions.")

BITS = 64
R = 1 << BITS
ROOT = Path(__file__).resolve().parent


def up(n, d):
    assert d > 0 and n >= 0
    return (n+d-1)//d


@cache
def weights(h):
    """Upper bounds for R * 2^(i/h), for 0 <= i < h."""
    lo, hi = R, 2*R
    target = 2*R**h
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**h < target:
            lo = mid
        else:
            hi = mid
    assert lo**h < target <= hi**h
    v = [R]
    for _ in range(1, h):
        v.append(up(v[-1]*hi, R))
    return v


def private(q):
    """Private-slot polynomials, each scaled by R^6."""
    table = [[[0]*7 for _ in range(3)] for _ in range(3)]
    for i, j, k in product(range(3), repeat=3):
        d = i+j+k
        multinomial = comb(d, k)*comb(i+j, j)
        v = multinomial * q[0]**i * q[1]**j * q[2]**k * R**(6-d)
        for incoming in range(3-j):
            table[incoming][k][d] += v
    return table


def value(p, num, den):
    """Sum over the shared-simplex copies, then remove the empty row."""
    gap = den-3*num
    assert gap > 0
    z = sum(c*num**i*gap**(6-i) for i, c in enumerate(p))
    return up(den*z, R**5 * gap**7) - p[0]//R**5


def series(p, num, den, h):
    """Alternative that retains coefficients through the total degree needed."""
    f = []
    for m in range(1, h+2):
        z = sum(comb(m, k)*3**(m-k)*c for k, c in enumerate(p[:m+1]))
        f.append(up(z*num**m, R**5*den**m))
    return f


def conv(a, b, h):
    """Integer convolution via digits wider than the sum of all coefficients."""
    length = min(h+1, len(a)+len(b)-1)
    width = (sum(a)*sum(b)).bit_length()
    if not width:
        return [0]*length
    size = (width+7)//8

    def pack(x):
        return int.from_bytes(b''.join(c.to_bytes(size,'little') for c in x), 'little')

    raw = pack(a)*pack(b)
    data = (raw % (1 << (8*size*length))).to_bytes(size*length,'little')
    return [int.from_bytes(data[i:i+size], 'little') for i in range(0, len(data), size)]


def transfer(mode, A, roots, step, k, den):
    """Contract the cycles. Scale each scalar or polynomial by R."""
    h = len(roots)
    if mode == 0:
        # Ignore the cross-row condition and use a scalar generating function.
        p = [sum(row) for row in zip(*A[0])]
        z = R
        for x in roots:
            z = up(z*value(p, k*x, den), R)
        return z

    if mode == 1:
        def entry(p, x):
            return value(p, k*x, den)

        def prod(a, b):
            return up(a*b, R)

        add = sum
        score = R
    else:
        assert mode == 2

        def entry(p, x):
            return series(p, k*x, den, h)

        def prod(a, b):
            return [up(c, R) for c in conv(a, b, h)]

        def add(parts):
            return list(map(sum, zip(*parts, strict=True)))

        score = [R]

    for start in range(gcd(step, h)):
        block = None
        r = start
        while True:
            local = [[entry(p, roots[r]) for p in row] for row in A]
            if block is None:
                block = local
            else:
                block = [[add(prod(block[i][m], local[m][j]) for m in range(3))
                          for j in range(3)] for i in range(3)]
            r = (r+step) % h
            if r == start:
                break
        score = prod(score, add(block[i][i] for i in range(3)))
    return score if mode == 1 else score[h]


def positions(n, a, b, c, h):
    v = sorted((x*h+n//2) % n-n//2 for x in (0,a,b,c))
    return tuple(x-v[0] for x in v[1:])


def test(n, a, b, c, mode, h, k, exp):
    assert 0 < h < n and gcd(h,n) == 1
    U = positions(n, a, b, c, h)
    assert 0 < U[0] < U[1] < U[2] and 4*U[2] < n and gcd(h,*U) == 1
    assert 0 < k < 1 << exp
    roots = weights(h)
    q = [(roots[u%h] << (u//h))-R for u in U]
    z = transfer(mode, private(q), roots, U[2]-U[1], k, R << exp)
    # The coefficient is at most (z/R) * (2^exp/k)^(2h) * 2^(1-h).
    lhs = (z*z) << (4*h*exp)
    rhs = k**(4*h) << (n+2*(h-1)+2*BITS)
    assert 0 < lhs < rhs, (n, a, b, c, h, mode)


def certificates():
    methods = Counter()
    points = []
    with (ROOT/"certificates.csv").open() as f:
        reader = csv.reader(f)
        assert next(reader) == "n,a,b,c,mode,h,k,exp".split(",")
        for row in reader:
            args = tuple(map(int,row))
            test(*args)
            methods[args[4]] += 1
            points.append(args[:4])
    assert points == sorted(set(points), reverse=True)
    assert methods == {0:2925, 1:32, 2:2}
    assert len(set(n for n, *_ in points)) == 38
    print(len(points), "certified by method:", dict(methods))
    return points


if __name__ == "__main__":
    certificates()
