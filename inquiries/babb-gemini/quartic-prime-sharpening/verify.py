#!/usr/bin/env python3
"""Exact path contractions and finite chamber tests.

The interval and moment routines adapt quartic-dyadic/verify.py."""
import csv
import math
from collections import defaultdict, Counter
from functools import lru_cache
from fractions import Fraction
from itertools import product
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required. Remove -O.")

ROOT = Path(__file__).resolve().parent
K = 4096
B = 1 << 40
Q = 1099325578240
CAP = 16 * K
H = 200
LOW = 1409
HIGH = 1460


def input_rows(name):
    with (ROOT / name).open(newline="", encoding="ascii") as fh:
        yield from csv.DictReader(fh)


def is_prime(n):
    return n > 1 and all(n % h for h in range(2, math.isqrt(n) + 1))


def power_table():
    assert (Q - 1) ** K * 2 < B ** K <= Q ** K * 2
    terms = [B]
    for _ in range(CAP):
        terms.append(-(-terms[-1] * Q // B))
    assert all(x >= y for x, y in zip(terms, terms[1:]))
    return terms


EXP2 = power_table()


class Widths:
    """Pack the 200 possible and 200 immediate multipliers in one integer.

    For dyadic intervals, an odd argument is a center measured from zero.
    An even argument is the difference of two nonzero centers, with twice
    the uncertainty.  For exact primes every argument has zero uncertainty.
    """
    def __init__(self, p, modulus, is_box):
        self.p = p
        self.m = modulus
        self.half = modulus // 2
        self.box = is_box
        hmax = min(H, (modulus - 1) // 8) if is_box else H
        self.bounds = [(h, 1 << (h - 1),
                        (modulus * (16*p - 23*h) - 1) // (64*p),
                        (modulus * (16*p - 151*h) - 1) // (64*p))
                       for h in range(1, hmax+1)]
        self.values = [None] * (H+1)
        if modulus <= 8192:
            self.masks = [self.make_mask(k) for k in range(self.half+1)]
            self.masks.extend(self.masks[-2 if modulus % 2 == 0 else -1:0:-1])
            assert len(self.masks) == modulus
        else:
            self.masks = self

    def make_mask(self, k):
        m, half = self.m, self.half
        mult = (2 - k % 2) if self.box else 0
        immediate = possible = 0
        for h, bit, outer, inner in self.bounds:
            distance = abs((h*k + half) % m - half) + h*mult
            if distance <= outer:
                possible |= bit
                if distance <= inner:
                    immediate |= bit
        return possible | (immediate << H)

    @lru_cache(None)
    def __getitem__(self, k):
        return self.make_mask(k % self.m)

    def distance_table(self, h):
        m, p = self.m, self.p
        numerator = m * (16*p - 23*h)
        last = (numerator-1) // (64*p)
        # d has units 1/m, so this table also applies when m is prime.
        values = [EXP2[min(CAP, (64*(numerator-64*p*d)) // (h*m))]
                  for d in range(last+1)]
        self.values[h] = values
        return values

    def test(self, x, y, z, wanted):
        masks = self.masks
        hs = (masks[x] & masks[y] & masks[z] & masks[x-y]
              & masks[x-z] & masks[y-z])
        if hs >> H:
            return 0
        if not hs:
            return wanted
        m, half = self.m, self.half
        while hs:
            bit = hs & -hs
            hs -= bit
            h = bit.bit_length()
            a, b, c = sorted(((h*x+half) % m - half,
                              (h*y+half) % m - half,
                              (h*z+half) % m - half))
            radius = h if self.box else 0
            t = self.values[h]
            if t is None:
                t = self.distance_table(h)
            if wanted & 1:
                shift = max(0, radius-a)
                if (t[0]+t[shift+max(0, a+radius)]
                        + t[shift+b+radius]+t[shift+c+radius] < B):
                    wanted ^= 1
            if wanted & 2:
                shift = max(0, radius+c)
                if (t[0]+t[shift+max(0, radius-c)]
                        + t[shift+radius-b]+t[shift+radius-a] < B):
                    wanted ^= 2
            if not wanted:
                break
        return wanted


def cover():
    # At depth 12 a prime of this range has at most one numerator on
    # an axis, with no interior dyadic boundaries through a positive point.
    primes = [p for p in range(LOW, HIGH) if is_prime(p)]
    exact = [Widths(p, p, False) for p in primes]
    prime_sets = [0]*4096
    nums = [[None]*4096 for _ in primes]
    for i, p in enumerate(primes):
        assert p < 4096 and p % 2
        for a in range(1, p):
            k = 4096*a//p
            assert nums[i][k] is None
            nums[i][k] = a
            prime_sets[k] |= 1 << i

    count = 0
    remaining = set()

    def points(x, y, z, signs):
        nonlocal count
        bits = prime_sets[x] & prime_sets[y] & prime_sets[z]
        while bits:
            bit = bits & -bits
            bits -= bit
            i = bit.bit_length()-1
            p, row = primes[i], nums[i]
            a, b, c = row[x], row[y], row[z]
            if a >= b or b >= c or a+b > c:
                continue
            if max(a, b-a, c-b) > p-c:
                continue
            count += 1
            missing = exact[i].test(a, b, c, signs)
            for flag, direction in ((1, 1), (2, -1)):
                if missing & flag:
                    key = (p, a, b, c, direction)
                    assert key not in remaining
                    remaining.add(key)

    summaries = defaultdict(lambda: [0, 0, 0])
    intervals = {(p,d): Widths(p, 2 << d, True) for p, levels in
                 ((LOW, range(13)),) for d in levels}
    offsets = tuple(product(range(2), repeat=3))

    def visit(p, d, x, y, z, signs):
        stats = summaries[p, d]
        stats[0] += 1
        n = 1 << d
        if (x > y+1 or y > z+1 or 4*z > 3*n or x+z > n or
                y+z-x > n+1 or 2*z-y > n+1 or x+y > z+1):
            stats[1] += 1
            return
        w = intervals[p, d].test(2*x+1, 2*y+1, 2*z+1, signs)
        if not w:
            return
        stats[2] += 1
        if p == LOW and d == 12:
            points(x, y, z, w)
        else:
            assert d < 18
            for a, b, c in offsets:
                visit(p, d+1, 2*x+a, 2*y+b, 2*z+c, w)

    visit(LOW, 0, 0, 0, 0, 3)
    expected = [tuple(map(int, row.values())) for row in input_rows("cover.csv")]
    actual = [(*k, *s) for k, s in sorted(summaries.items())]
    assert actual == expected, actual
    print("Cubes", sum(s[0] for s in summaries.values()),
          "prime points", count, "remaining signs", len(remaining))
    assert count == 300965 and len(remaining) == 6140
    assert sum(s[0] for s in summaries.values()) == 13493513
    return remaining



def monomials():
    # Count words of length up to eight with a specified occupancy vector.
    words = {(0, 0, 0, 0): 1}
    for k in sorted(product(range(3), repeat=4), key=sum):
        if sum(k):
            words[k] = sum(words[k[:j] + (k[j]-1,) + k[j+1:]]
                           for j in range(4) if k[j])
    del words[(0,)*4]
    return words


WORDS = monomials()


def square():
    coeff = Counter()
    for i, a in WORDS.items():
        for j, b in WORDS.items():
            coeff[tuple(x+y for x, y in zip(i, j))] += a*b
    return coeff


SQUARE = square()


def mean(j):
    if j == 0:
        return Fraction(1)
    return ((Fraction(2)**j - Fraction(2)**(-j)) * 500 / (693*j))


def compression(key, e):
    p, a, b, c, sign = key
    assert is_prime(p) and p > e > 0 and sign in (-1, 1)
    residues = sorted((e*sign*t) % p for t in (0, a, b, c))
    # Rotate beyond a single gap longer than three quarters of the circle.
    gaps = [residues[i+1]-residues[i] for i in range(3)]+[p-residues[-1]]
    assert 4*max(gaps) > 3*p
    start = residues[(gaps.index(max(gaps))+1) % 4]
    u = tuple(sorted((x-start) % p for x in residues))
    assert u[0] == 0 and len(set(u)) == 4 and math.gcd(e, *u) == 1
    assert u != (0, 3, 4, 5) or e != 1
    return u


UNIT = 1 << 32


@lru_cache(None)
def theta_powers(e, r):
    """Floor 2^(r/e) in units 1/UNIT."""
    assert 0 <= r < e
    low, high = UNIT, 2*UNIT
    threshold = (UNIT**e) << r
    while low+1 < high:
        mid = (low+high) // 2
        if mid**e > threshold:
            high = mid
        else:
            low = mid
    assert low**e <= threshold < (low+1)**e
    return low


@lru_cache(None)
def scalar_coeffs(num):
    t = Fraction(num, 16)
    coeff = [Fraction(0)]*17
    for m in range(2, 17):
        coeff[m] = mean(m-4) * t**(2*m-8)
    lcm = math.lcm(*(x.denominator for x in coeff))
    return lcm, [int(x*lcm) for x in coeff]


def scalar(key, e, num):
    p = key[0]
    u = compression(key, e)
    assert num > 0
    # Upper bounds on each grouped numerator, lower on their total for p_g.
    low, upper = 0, Counter()
    for y in u:
        q, r = divmod(y, e)
        v = theta_powers(e, r)
        low += v << q
        upper[r] += (v+1) << q
    high = sum(upper.values())
    slots = list(upper.values()) + [0]*(4-len(upper))
    powers = [[v**(2*j) for j in range(5)] for v in slots]
    sums = [0]*17
    for (a,b,c,d), v in SQUARE.items():
        sums[a+b+c+d] += (v*v * powers[0][a] * powers[1][b]
                          * powers[2][c] * powers[3][d])
    den, factors = scalar_coeffs(num)
    # Clear all powers low^(2m) by Horner evaluation.
    value = 0
    for m in range(2,17):
        value = value * low**2 + sums[m]*factors[m]
    lhs = value * high**8
    rhs = den * UNIT**8 * low**32
    rounded = -(-lhs // rhs)
    assert rounded**e < 1 << (2*p), (key,e,num)


def scalar_rows():
    keys = []
    for row in input_rows("moments.csv"):
        data = tuple(map(int, row.values()))
        keys.append(data[:5])
        scalar(data[:5], *data[5:])
    assert len(keys) == 6067 and keys == sorted(set(keys))
    print("Scalar fourth moments", len(keys))
    return set(keys)



ORD = (0, 1, 2, 1, 2)
IDX = list(product(range(3), repeat=4))
PENDING = {(1409, 50, 396, 459, -1), (1439, 329, 464, 828, 1)}


def determinant(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * v * determinant([r[:j]+r[j+1:] for r in a[1:]])
               for j, v in enumerate(a[0]))


def cofactor(a):
    return [[(-1)**(i+j) * determinant([r[:j]+r[j+1:] for r in a[:i]+a[i+1:]])
             for j in range(len(a))] for i in range(len(a))]


def identity(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    # Contraction matrices have order three or five.
    bt = transpose(b)
    if len(b) == 3:
        return [[x*d+y*e+z*f for d,e,f in bt] for x,y,z in a]
    return [[x*d+y*e+z*f+u*g+v*h for d,e,f,g,h in bt] for x,y,z,u,v in a]


def trace(a):
    return sum(a[i][i] for i in range(len(a)))


@lru_cache(None)
def local_words(state, n, r, output, u, v):
    h, g = ORD[state], ORD[output]
    k = 2-h-n-r
    if k < 0 or k+g+u+v == 0:
        return 0, 0
    if state < 3 and output < 3:
        counts = (k, g, u, v)
        factor = 1
    elif n or r:
        return 0, 0
    elif state == 0 and output >= 3:
        counts = (2+g, u, v)
        factor = 2
    elif state == 4 and output < 3:
        counts = (g, u, v)
        factor = -1
    elif state == 3 and output >= 3:
        counts = (1+g, u, v)
        factor = 1
    else:
        return 0, 0
    length = 0
    for count in counts:
        length += count
        factor *= math.comb(length, count)
    return k, factor


def entries(wraps, n, r, u, v, left_split, right_split):
    # Return a matrix indexed by the incoming and outgoing states.
    a, b, c, d = wraps
    M = [[0]*5 for _ in range(5)]
    for i in range(3 if left_split else 5):
        for j in range(3 if right_split else 5):
            k, m = local_words(i, n, r, j, u, v)
            M[i][j] = m << (a*k+b*ORD[j]+c*u+d*v)
    return M


def transform(table, bases):
    # Table is indexed by the four low-slot states and has 5 by 5 values.
    # Mix each external low-slot state independently.
    data = [[v for row in table[k] for v in row] for k in IDX]
    shift = 81
    for matrix in bases:
        shift //= 3
        for start in range(0, 81, 3*shift):
            for j in range(start, start+shift):
                vectors = list(zip(data[j], data[j+shift], data[j+2*shift]))
                for h, (x, y, z) in enumerate(matrix):
                    data[j+h*shift] = [x*a+y*b+z*c for a,b,c in vectors]
    return [[row[k:k+5] for k in range(0, 25, 5)] for row in data]


def transfer(P, matrices):
    out = [[0]*5 for _ in range(5)]
    for M in matrices:
        H = multiply(transpose(M), multiply(P, M))
        for i in range(5):
            for j in range(5):
                out[i][j] += H[i][j]
    return out


def chains(e, d1, d2, d3):
    # Build the cycles directly, then measure the distances of any chords.
    groups = []
    for start in range(math.gcd(e, d1)):
        seq = [start]
        while (seq[-1]-d1) % e != start:
            seq.append((seq[-1]-d1) % e)
        n = len(seq)
        sep = n//2
        for d in (d2, d3):
            point = (start-d) % e
            if point in seq:
                t = seq.index(point)
                sep = min(sep, t, n-t)
        m = (n+sep-1)//sep
        groups += [seq[i*n//m:(i+1)*n//m] for i in range(m)]
    assert sorted(x for g in groups for x in g) == list(range(e))
    for group in groups:
        assert (group[-1]-d1) % e not in group
        assert all((x-y) % e not in (d2,d3) for x in group for y in group)
    return groups


def norm_check(key, e, classes, scale, flat):
    p = key[0]
    slots = tuple(reversed(compression(key, e)))
    diff = tuple((slots[0]-u) % e for u in slots[1:])
    assert len(set(diff)) == 3 and min(diff) > 0
    assert classes in (1, 2, 8) and 0 < scale <= 32
    assert len(flat) == 43*classes
    groups = chains(e, *diff)
    ends = {g[-1] for g in groups}
    det2 = 1
    out, incoming = {}, {}
    for edge, size in enumerate((5, 3, 3)):
        matrices = []
        for _ in range(classes):
            matrices.append([flat[i:i+size] for i in range(0, size*size, size)])
            flat = flat[size*size:]
        for i in (ends if edge == 0 else range(e)):
            row = matrices[i*classes//e]
            col = (i+slots[edge+1]) % e
            R = theta_powers(e, col) >> 20
            assert R**e <= 1 << (12*e+col) < (R+1)**e
            H = 1 << (12+scale)
            gains = [R**h * H**(2-h) for h in ORD[:size]]
            G = [[v*g for v,g in zip(a, gains)] for a in row]
            # Scalar rescaling leaves the comparison unchanged.
            div = math.gcd(*(v for a in G for v in a))
            assert div > 0
            G = [[v//div for v in a] for a in G]
            F = cofactor(G)
            d = determinant(G)
            assert d != 0
            assert multiply(transpose(F), G) == [
                [d * int(h == k) for k in range(size)] for h in range(size)]
            out[edge, i] = G
            incoming[edge, (i-diff[edge]) % e] = F
            det2 *= d*d
    assert not flat
    step = diff[0]
    split = math.gcd(step, e)
    product_sq = 1
    for group in groups:
        L = incoming[0, group[0]]
        P = multiply(transpose(L), L)
        for i in group:
            wraps = [(i+u)//e for u in slots]
            mats = {t: entries(wraps, *t, (i+step) % e < split, i < split)
                    for t in IDX}
            basis = [incoming[1,i], incoming[2,i], out[1,i], out[2,i]]
            P = transfer(P, transform(mats, basis))
        G = out[0, group[-1]]
        value = trace(multiply(G, multiply(P, transpose(G))))
        assert value > 0
        product_sq *= value
    assert product_sq < det2 << p, key
    return ((det2 << p)//product_sq).bit_length()-1


def path_rows():
    results = {}
    for source in input_rows("paths.csv"):
        row = list(source.values())
        p,x,y,z,s,e,j,c,o,k = map(int, row[:-1])
        a = (p,x,y,z,s)
        assert a not in results and j == 1 and o == 0
        results[a] = norm_check(a, e, c, k, list(map(int, row[-1].split())))
    assert len(results) == 71
    print("Path comparisons", len(results), "minimum floor margin",
          min(results.values()), flush=True)
    return set(results)


def lower():
    p, e = 1459, 41
    slots = tuple(reversed(compression((p, 135, 606, 955, -1), e)))
    assert slots == (344, 281, 43, 0)
    cycle = [(-j*(344-281)) % e for j in range(e)]
    assert len(set(cycle)) == e
    total = 0
    for position in range(-1, e):
        prod = identity(3)
        for i in cycle:
            u = int(i == position)
            n = int((i+344-43) % e == position)
            wraps = [(i+r)//e for r in slots]
            M = entries(wraps, n, 0, u, 0, True, True)
            prod = multiply(prod, [r[:3] for r in M[:3]])
        total += trace(prod)
    assert total**2 > 1 << p
    print("All-split lower sum", total)


if __name__ == "__main__":
    lower()
    left = path_rows()
    moments = scalar_rows()
    assert not left & moments and not (left | moments) & PENDING
    assert cover() == left | moments | PENDING
    print("Unresolved signs", sorted(PENDING))
