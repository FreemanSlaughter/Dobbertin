"""A direct check of the joint distribution of spectral polynomial and nullity.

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


def terms(n, t):
    """Enumerate the determinant's terms (wraps, w-degree, selected rows)."""
    def visit(i, used, shift, rows):
        if i == n:
            assert shift % n == 0
            yield shift // n, rows.bit_count(), rows
            return
        for step in (0, 1, t):
            col = 1 << ((i + step) % n)
            if not used & col:
                new = rows | (1 << i) if step == t else rows
                yield from visit(i+1, used | col, shift + step, new)
    return list(visit(0, 0, 0, 0))


def corank(n, cols):
    """Binary elimination on the columns of a linearized trinomial."""
    basis = [0]*n
    for v in cols:
        while v:
            b = v.bit_length() - 1
            if basis[b]:
                v ^= basis[b]
            else:
                basis[b] = v
                break
    return basis.count(0)


def check(n):
    modulus, powers = field(n)
    size = len(powers)
    seen = set()
    reps = []
    for r in range(size):
        if r not in seen:
            orb = {(r << i) % size for i in range(n)}
            seen.update(orb)
            reps.append((r, len(orb)))
    assert len(seen) == size
    units = [i for i in range(1, n) if gcd(i, n) == 1]
    supports = 0
    for t in units:
        if t - 1 not in units:
            continue
        monomials = terms(n, t)
        positions = sorted(set((j,b) for j,b,_ in monomials))
        target = None
        for a in units:
            coeffs = [[] for _ in positions]
            for j, b, rows in monomials:
                # d_i = d^(2^((ia) mod n)).
                e = sum(1 << ((a*i) % n) for i in range(n) if rows >> i & 1)
                coeffs[positions.index((j,b))].append(e)
            row_data = [(powers[i] ^ powers[(i << a) % size],
                         (i << ((a*t) % n)) % size) for i in range(n)]
            freq = Counter()
            # Replacing d by d^2 rotates the matrix and preserves the pair.
            for r, multiplicity in reps:
                f = []
                for terms_here in coeffs:
                    c = 0
                    for e in terms_here:
                        c ^= powers[r*e % size]
                    assert c in (0,1)
                    f.append(c)
                trace = 0
                for i in range(n):
                    trace ^= powers[(r << i) % size]
                assert f[positions.index((1,1))] == trace
                dim = corank(n, (u ^ powers[(v+r) % size] for u,v in row_data))
                assert sum(f) % 2 == int(dim == 0)
                freq[tuple(f), dim] += multiplicity
            assert sum(freq.values()) == size
            if target is None:
                target = freq
            assert freq == target, (n,t,a)
            supports += 1
    print(f'n={n:2}, modulus=X^{n}+{modulus:#x}, '
          f'{supports:3} ordered (t,a), {supports*size:,} tuples verified')


for degree in (3,5,7,9,11,13):
    check(degree)
