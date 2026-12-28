"""Verify binary-field collision certificates for cubic powers in prime-power dimension."""
from functools import lru_cache
from itertools import zip_longest
from math import isqrt
import sys

if not __debug__:
    raise SystemExit('Use Python with assertions enabled.')


@lru_cache(maxsize=1)
def parameters(p, n):
    assert p > 2 and all(p % i for i in range(2, isqrt(p)+1))
    t = n
    while t % p == 0:
        t //= p
    assert t == 1
    m = p*n
    H = sorted({pow(i, n, m) for i in range(1, p)})
    assert len(H) == p-1 and 1 in H
    assert all(h*k % m in H for h in H for k in H)
    assert pow(2, n, m) in H and pow(2, n//p, m) not in H
    # List the period representatives in exactly the order used for encoding.
    seen = {0}
    reps = [n]
    for i in range(1, n):
        if i not in seen:
            seen.update(i*h % n for h in H)
            reps.extend(i+n*j for j in range(p-1))
    assert len(reps) == n
    return H, reps


def check(p,n,b,c,k,y):
    assert 0 < b < n and 0 < c < n and b != c
    assert 0 <= k < n and 0 <= y < (1 << n)
    H, reps = parameters(p,n)
    m = p*n
    mask = (1 << m)-1
    # Arithmetic modulo X^m+1, followed by the quotient by Phi_m.
    # Vanishing modulo Phi_m is invariance under rotation by n.
    def rotate(f, i):
        return ((f << i) & mask) ^ (f >> (m-i))

    def multiply(idx, f):
        result = 0
        for i in idx:
            result ^= rotate(f, i)
        return result

    def poly(idx):
        data = bytearray((m+7)//8)
        for i in idx:
            data[i//8] ^= 1 << (i % 8)
        return int.from_bytes(data, 'little')

    X = [reps[1]] + ([reps[k]] if k else [])
    Y = [v for i, v in enumerate(reps) if y >> i & 1]
    xs, ys = [], []
    for exponent in [0,b,c]:
        e = pow(2,exponent,m)
        mult = [h*e % m for h in H]
        xs.append([j*i % m for j in X for i in mult])
        ys.append(poly(j*i % m for j in Y for i in mult))
    u,v,w = map(poly, xs)
    assert u != rotate(u, n) and u ^ 1 != rotate(u ^ 1, n)
    x1,x2,x3 = ys
    z = u ^ v ^ w
    z ^= multiply(xs[0], v ^ w ^ x2 ^ x3)
    z ^= multiply(xs[1], w ^ x1 ^ x3)
    z ^= multiply(xs[2], x1 ^ x2)
    assert z == rotate(z,n), (p,n,b,c,k)


def verify(jobs, path):
    count = 0
    with open(path) as f:
        for job, row in zip_longest(jobs, f):
            assert job and row
            p,n,b,c,k,y = row.strip().split(',')
            assert tuple(map(int,(p,n,b,c))) == job
            check(*job,int(k),int(y,16))
            count += 1
    print('Verified',count,'prime-power collision certificates.')


if __name__ == '__main__':
    with open(sys.argv[1]) as f:
        verify((tuple(map(int,row.split())) for row in f),sys.argv[2])

