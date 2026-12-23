"""Verify the exponent census and basic rank invariants in ranks23.csv."""
from math import gcd, isqrt
import csv
import sys

n = 23
M = 2**n - 1
L = 2**(n-1)
assert M == 47 * 178481
for p in [47, 178481]:
    assert all(p % j for j in range(2, isqrt(p) + 1))


def rot(d):
    return min((d << i) % M for i in range(n))


def representative(d):
    return min(rot(d), rot(pow(d, -1, M)))


standard = {representative(d) for d in [2**11+3, 2**11+2**17-1, M-1]}
for i in range(1, n):
    standard.add(representative(1+2**i))
    standard.add(representative(1-2**i+2**(2*i)))

seen = set()
full = set()
size = prev = 0
with open(sys.argv[1] if len(sys.argv) > 1 else 'ranks23.csv') as source:
    for row in csv.DictReader(source):
        k, d, e, r = (int(row[key]) for key in ('n', 'd', 'inverse', 'rank'))
        if k != n:
            continue
        assert prev < d <= e < M and gcd(d, M) == 1
        assert rot(d) == d and rot(pow(d, -1, M)) == e
        assert 0 <= r <= L and r % 2 == 0 and r % n in (0, 1)
        if r == L:
            full.add(d)
        size += n if d == e else 2*n
        seen.add((r, d, e))
        prev = d
assert full == standard
assert size == 46*178480
print(f'{len(seen)} classes covering all {size} units, {len(full)} standard classes at full rank.')
best = max(r for r,d,e in seen if r < L)
print(f'Next highest rank {best} attained by', sorted((d,e) for r,d,e in seen if r == best))
print('Self-inverse classes (rank, d, inverse)', sorted((r,d,e) for r,d,e in seen if d == e))
