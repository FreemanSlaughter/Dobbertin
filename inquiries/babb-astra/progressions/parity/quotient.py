"""Three-dimensional carry quotient for quartic progression parity.

Run python3 -B quotient.py here. Optional --six adds the larger bulk rank.
"""
from itertools import product
from math import gcd
import sys

from verify import partitions

if not __debug__:
    raise SystemExit("Run without -O")

COLORS = range(4)
# Images of e_0, ..., e_3 in F_2^4 / <1111>, packed low bit first.
BASIS = (1, 2, 4, 7)
IDENTITY = BASIS[:3]


def apply(matrix, x):
    """The three columns encode a linear map on packed bit vectors."""
    return ((matrix[0] if x & 1 else 0) ^
            (matrix[1] if x & 2 else 0) ^
            (matrix[2] if x & 4 else 0))


def local(window):
    counts = [window.count(i) for i in COLORS]
    pattern = sorted(counts)
    if pattern == [1, 1, 1, 1]:
        return IDENTITY
    if pattern == [0, 1, 1, 2]:
        r = counts.index(2)
        accepts = (r, counts.index(0))
    elif pattern == [0, 0, 1, 3]:
        r = counts.index(3)
        accepts = tuple(i for i in COLORS if not counts[i])
    else:
        return (0, 0, 0)
    return tuple(BASIS[r] if i in accepts else 0 for i in range(3))


def build():
    # The oldest source color occupies the low two bits.
    matrices = []
    for code in range(256):
        word = tuple((code >> (2*i)) & 3 for i in COLORS)
        a = local(word)
        for p in COLORS:
            counts = [(word+(p,)).count(i) for i in COLORS]
            pairs = [i for i in COLORS for _ in range(counts[i]//2)]
            expected = BASIS[pairs[0]] if len(pairs) == 1 else 0
            assert apply(a, BASIS[p]) == expected
        matrices.append(a)
    return matrices


GATES = build()


def words(n):
    """All onto words naming colors in order of first occurrence."""
    word = [0]*n

    def extend(i, used):
        if n-i < 4-used:
            return
        if i == n:
            yield tuple(word)
            return
        for a in range(min(used+1, 4)):
            word[i] = a
            yield from extend(i+1, max(used, a+1))

    yield from extend(1, 1)


def word_test(n):
    # All products belong to the same small collection of linear maps.
    maps = sorted(set(GATES))
    assert len(maps) == 26
    index = {m:i for i, m in enumerate(maps)}
    tables = [[index[tuple(apply(a, x) for x in b)] for b in maps]
              for a in GATES]
    trace = [(a ^ (b >> 1) ^ (c >> 2)) & 1 for a,b,c in maps]
    start = index[IDENTITY]
    ks = [k for k in range(1,16) if gcd(k,n)==1]
    residues = sorted({k % n for k in ks})
    order = {k:[i*k % n for i in range(n)] for k in residues}
    degrees = [sum(1 << (i*pow(k,-1,n) % n) for i in COLORS)
               for k in residues]
    expected = dict(zip(residues, partitions(n, degrees), strict=True))
    totals = dict.fromkeys(residues, 0)
    for word in words(n):
        steps = [tables[word[i-3] + 4*word[i-2] + 16*word[i-1] + 64*word[i]]
                 for i in range(n)]
        for k, seq in order.items():
            s = start
            for i in seq:
                s = steps[i][s]
            totals[k] += trace[s]
    for k in ks:
        assert totals[k % n] == expected[k % n]
    print(f'n={n}, {len(ks)} checks, exact counts by k mod n: {totals}')
    return totals, len(ks)


def sparse_columns():
    # For each fresh carry coordinate, map a source triple to pairs
    # (new source triple, outgoing carry coordinate), grouped by input letter.
    return [[[(triple//4 + 16*d + 64*j)
              for j in range(3) if GATES[triple + 64*d][p] & (1 << j)]
             for triple in range(64)] for p,d in product(range(3), COLORS)]


EDGES = sparse_columns()


def insert(pivots, v):
    while v:
        i = v.bit_length()-1
        if i not in pivots:
            pivots[i] = v
            return
        v ^= pivots[i]


def bulk(limit):
    # Layout 64*r+t, with t the source triple and r the list of already
    # emitted carry coordinates, written most significant trit first.
    gate = [[sum(1 << bit for d in COLORS for bit in EDGES[4*p+d][t])
             for t in range(64)] for p in range(3)]
    basis = [1 << i for i in range(64)]
    ranks = [len(basis)]
    for _ in range(limit):
        pivots = {}
        for v in basis:
            # Extension by one new input carry uses all three basis vectors.
            for step in gate:
                x, y = v, 0
                while x:
                    i = (x & -x).bit_length()-1
                    y ^= step[i % 64] << (192*(i//64))
                    x &= x-1
                insert(pivots, y)
        basis = list(pivots.values())
        ranks.append(len(basis))
    print("Bulk ranks", ranks)
    assert ranks == [64, 72, 152, 366, 932, 2488, 7014][:limit+1]
    return ranks


def queue_test(k, counts, ranks):
    """Check the normalized trace with actual matrices on the cyclic queue."""
    # The next incoming carry is the most significant trit of r.
    tail = 3**(k-1)
    size = 64*3**k
    unit = [1 << i for i in range(size)]

    def graph(letters):
        return [[192*(r % tail) + bit for d in letters
                 for bit in EDGES[4*(r//tail)+d][t]]
                for r in range(3**k) for t in range(64)]

    # Right multiplication of a column-packed matrix by a sparse one.
    def right(a, b):
        out = []
        for bcol in b:
            v = 0
            for i in bcol:
                v ^= a[i]
            out.append(v)
        return out

    zero, two = graph([0]), graph([2])
    binary, full = graph([0,1]), graph(COLORS)
    x = unit
    for _ in range(k+4):
        x = right(x,binary)
    assert not any(x)
    powers = [unit]
    for h in range(1, max(counts)):
        powers.append(right(powers[-1], full))
        if h <= k:
            pivots = {}
            for v in powers[-1]:
                insert(pivots,v)
            assert len(pivots) == ranks[h] * 3**(k-h)
    for n, table in counts.items():
        if gcd(k,n)!=1:
            continue
        parity = 0
        for d in range(2, min(k+3,n-1)+1):
            a = b = right(powers[n-d-1],two)
            for _ in range(d-1):
                a, b = right(a,binary), right(b,zero)
            out = right([v ^ w for v,w in zip(a,b)], zero)
            parity ^= sum((v >> i) & 1 for i,v in enumerate(out)) & 1
        assert parity == table[k % n] % 2
    print(f'k={k}, queue dimension {size}, normalized traces and ranks passed')


if __name__ == '__main__':
    if sys.argv[1:] not in ([], ['--six']):
        raise SystemExit('usage: python3 -B quotient.py [--six]')
    data = {n:word_test(n) for n in (5,7,9,11)}
    print("Coprime pairs checked", sum(row[1] for row in data.values()))
    ranks = bulk(6 if '--six' in sys.argv else 5)
    for k in (1,2,3):
        queue_test(k, {n:row[0] for n,row in data.items()}, ranks)
