"""A direct check of the joint distribution of the polynomial and traces.

Run under Python 3.10 or later. The proof is independent of this check.
"""
from collections import Counter
from math import gcd

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def field(n):
    """Find a modulus with a primitive residue X."""
    mask = (1 << n) - 1
    for tail in range(1, mask, 2):
        value, powers = 1, []
        while True:
            powers.append(value)
            value <<= 1
            if value > mask:
                value ^= (1 << n) | tail
            if value == 1:
                break
        if len(powers) == mask:
            # X is a unit and its powers visit every nonzero residue.
            assert set(powers) == set(range(1, mask + 1))
            return tail, powers
    raise AssertionError


def check(m):
    modulus, powers = field(m)
    size = len(powers)
    logs = [-1]*(size+1)
    for j, x in enumerate(powers):
        logs[x] = j

    def path(coeffs):
        # Matching polynomial of a path. Each unmatched vertex gets z*c_i,
        # and a matched edge has weight 1. The inputs are logs of the c_i.
        a, b = [1], []
        for c in coeffs:
            new = [0]+[powers[(logs[x]+c) % size] if x else 0 for x in a]
            for j,x in enumerate(b):
                new[j] ^= x
            a,b = new,a
        return a

    def cycle(coeffs):
        # Split according as the edge joining first and last is absent or present.
        p = path(coeffs)
        for j,x in enumerate(path(coeffs[1:-1])):
            p[j] ^= x
        return tuple(p)

    total = 0
    for g in range(1,m):
        if m % g or m//g < 3:
            continue
        n = m//g
        reps = []
        seen = set()
        for j in range(size):
            if j not in seen:
                orb = {(j << (g*i)) % size for i in range(n)}
                reps.append((j,len(orb)))
                seen.update(orb)
        target = None
        for a in range(1,n):
            if gcd(a,n) != 1:
                continue
            freq = Counter()
            for j,count in reps:
                c = [(-j << ((g*a*i) % m)) % size for i in range(n)]
                p = cycle(c)
                assert all(x == 0 or (logs[x] << g) % size == logs[x] for x in p)
                # Independent computation of both traces by powers.
                t1 = t2 = 0
                for i in range(n):
                    t1 ^= powers[((j+(j << (g*a))) << (g*i)) % size]
                    t2 ^= powers[(-j << (g*i)) % size]
                assert p[n]
                assert (powers[(logs[p[n-2]]-logs[p[n]]) % size] if p[n-2] else 0) == t1
                if n % 2:
                    assert p[1] == t2
                else:
                    u = 0
                    for idx in c[::2]:
                        u ^= powers[idx]
                    assert p[2] == (powers[(logs[u]*(1+(1<<g))) % size] if u else 0)
                freq[p,t1,t2] += count
            assert sum(freq.values()) == size
            if target is None:
                target = freq
            assert freq == target, (m,g,n,a)
            total += size
    print(f'm={m:2}, modulus=X^{m}+{modulus:#x}, {total:,} tuples verified')


for m in range(3,16):
    check(m)
