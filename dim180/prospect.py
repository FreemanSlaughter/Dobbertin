"""Proper-subfield classification and remaining search in dimension 360.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter, defaultdict
from math import gcd, isqrt, lcm, prod


def lucas(p, witness, factors):
    # All specified factors are already proved prime. For each prime r|p,
    # the order modulo r of the witness must be p-1, forcing r=p.
    assert prod(factors) == p-1
    assert pow(witness, p-1, p) == 1
    assert all(gcd(pow(witness, (p-1)//t, p)-1, p) == 1 for t in set(factors))


def M(n):
    return (1 << n) - 1


def representatives(n):
    assert n % 2 == 0
    for i in range(1, n//2):
        if gcd(i, n) == 1:
            s = 1 << i
            yield 'G', i, 1+s
            if i > 1:
                yield 'K', i, s*s-s+1
    if n % 5 == 0:
        yield 'D', 1, M(n)//M(n//5)-2


def standard(n):
    return {(e << i) % M(n) for _, _, e in representatives(n) for i in range(n)}


def by_residue(n, r):
    table = defaultdict(list)
    for d in standard(n):
        table[d % M(r)].append(d)
    return table


def main():
    L = lcm(M(180), M(120), M(72))
    a, p, h = 617280951149, 168692292721, 469775495062434961
    for x in (2, 3, 5, 7, 101, 151, 283, 1171, 7121, 21671147):
        assert all(x % t for t in range(2, isqrt(x)+1))
    lucas(a, 2, [2, 2, 7121, 21671147])
    lucas(h, 19, [2]*4 + [3, 3, 5, 7, 151, a])
    lucas(p, 11, [2]*4 + [3, 3, 5, 7, 101, 283, 1171])
    assert L*p*h == M(360)
    for t in (p, h):
        assert pow(2, 180, t) == t-1 and L % t != 0
        assert all(pow(2, 360//v, t) != 1 for v in (2, 3, 5))

    # The three maximal proper subfields meet in pairwise degrees 60,36,24.
    A, B, C = by_residue(120, 60), by_residue(72, 36), by_residue(360, 180)
    assert len({d % L for v in C.values() for d in v}) == 34560
    assert len(standard(360)) == 34560 == 360*len(list(representatives(360)))
    assert len(standard(180)) == 8640 == 180*len(list(representatives(180)))
    assert all(gcd(d, L) == 3 for v in C.values() for d in v)
    assert {d % M(180) for v in C.values() for d in v} == standard(180)
    count = Counter()
    for family, i, e in representatives(180):
        compatible = {(a, b) for a in A[e % M(60)] for b in B[e % M(36)]
                      if (a-b) % M(24) == 0}
        expected = {(d % M(120), d % M(72)) for d in C[e]}
        assert compatible == expected and len(C[e]) == len(expected)
        assert len(expected) % 2 == 0
        count[family] += len(expected) // 2
        if family == 'G':
            q, s = 1 << 180, 1 << i
            gold = [1+s, q+s] + ([5-2*q] if i == 1 else [])
            assert set(C[e]) == {(d << j) % M(360) for d in gold for j in (0, 180)}
    assert count == {'G': 49, 'K': 46, 'D': 1}
    print('compatible projection classes', *sorted(count.items()))
    print('residues modulo the proper-subfield lcm', len(standard(360)))
    print('unrestricted prime coordinates', p, h, 'both of order 360 for base 2')
    print('classes above non-Gold restrictions after gcd', 47*(p-1)*(h-1))
    print('residues up to sign per row on the largest prime', (h-1)//2)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Enable Python assertions')
    main()
