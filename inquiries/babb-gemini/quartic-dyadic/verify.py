#!/usr/bin/env python3
"""Independent integer checks for Fourth moments for four positions."""
import csv
import math
from collections import defaultdict, Counter
from functools import lru_cache
from fractions import Fraction
from itertools import product, combinations_with_replacement
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required. Remove -O.")

ROOT = Path(__file__).resolve().parent
K = 4096
B = 1 << 40
Q = 1099325578240
CAP = 16 * K
H = 200
LOW = 1471
HIGH = 1900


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
    assert [p for p in range(1460, LOW) if is_prime(p)] == []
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
                 ((LOW, range(13)), (HIGH, range(12, 19))) for d in levels}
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
            visit(HIGH, d, x, y, z, w)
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
    assert count == 1318911 and len(remaining) == 1997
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


def universal():
    assert sum(Fraction(1, i*2**i) for i in range(1, 17)) > Fraction(693, 1000)
    assert 73**8 < 2**23 * 10**8
    assert 5**8000 < 2**18577
    assert Fraction(23,16) + Fraction(18577,2000) == Fraction(10726,1000)
    assert Fraction(23,16) + 8 == Fraction(94375,10000)
    mult = {}
    for k, a in SQUARE.items():
        m = sum(k)
        mult[k] = (a*a * mean(m-4) * Fraction(24,25)**(2*m-8)
                   / math.perm(32, 2*m))
    ratios = {}
    for part in combinations_with_replacement(range(33), 4):
        if sum(part) == 32:
            total = sum(v * math.prod(math.perm(n, 2*k) for n, k in zip(part, row))
                        for row, v in mult.items())
            assert total < Fraction(73,10)
            ratios[part] = total
    assert len(ratios) == 351
    print("Coefficient ratios", len(ratios), "maximum", max(ratios.values()))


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
    assert len(keys) == 1991 and keys == sorted(set(keys))
    print("Scalar fourth moments", len(keys))
    return set(keys)



RADIUS = 1000
WEIGHT = 20000


@lru_cache(None)
def pair_tables():
    tables = defaultdict(Counter)
    for i, a in WORDS.items():
        for j, b in WORDS.items():
            row = tuple(x+y for x, y in zip(i[1:], j[1:]))
            tables[i[0], j[0]][row] += a*b
    return tables


def kernel(values, axis, adjustment):
    """Multiply by 1 + d^2/2 + d cos in one phase and clear WEIGHT."""
    out = Counter()
    for k, x in values.items():
        out[k] += (WEIGHT + adjustment**2) * x
        if not adjustment:
            continue
        for direction in (-1, 1):
            u = k[axis]+direction
            if 0 <= u <= 4:
                out[k[:axis]+(u,)+k[axis+1:]] += 100*adjustment*x
    return out


@lru_cache(None)
def row_tensor(r, shifts):
    scaled = {}
    for (a,b), table in pair_tables().items():
        scaled[a,b] = {
            k: (v * r[0]**(a+b) * r[1]**k[0] * r[2]**k[1] * r[3]**k[2]
                * RADIUS**(16-a-b-sum(k)))
            for k, v in table.items()}
    result = {}
    for (a,b), row in scaled.items():
        for i, delta in enumerate(shifts):
            row = kernel(row, i, delta)
        for (c,d), other in scaled.items():
            result[a,b,c,d] = sum(v * row.get(k,0) for k,v in other.items())
    return result


@lru_cache(None)
def transitions():
    each = list(product(range(3), repeat=4))
    return {key: [(x, tuple(i+j for i,j in zip(key,x)))
                  for x in each if all(i+j <= 2 for i,j in zip(key,x))]
            for key in each}


def contract(matrices):
    acc = {(0,0,0,0): 1}
    for mat in matrices:
        nxt = Counter()
        for key, val in acc.items():
            for x, dest in transitions()[key]:
                nxt[dest] += val * mat[x]
        acc = nxt
    return acc[(2,2,2,2)]


def grouped(key, e, d, radii, chosen):
    p = key[0]
    u = compression(key, e)
    assert len({(x-y) % e for x in u for y in u}) == 13
    assert 0 < d < 100 and min(radii) > 0
    assert chosen == sorted(set(chosen)) and chosen[0] >= 0 and chosen[-1] < e
    starts = sorted(x % e for x in u)
    radius = [radii[sum(v <= j for v in starts)-1] for j in range(e)]
    groups = {j: [(j-x) % e for x in u] for j in chosen}
    central = {i:j for j, rows in groups.items() for i in rows}
    assert len(central) == 4*len(chosen)
    multipliers = 1
    tables = {}
    signs = defaultdict(list)
    for i in range(e):
        slots = sorted(u, key=lambda x: (i+x) % e != central.get(i,i))
        r = []
        delta = []
        for x in slots:
            carry, j = divmod(i+x, e)
            r.append(radius[j] << carry)
            shift = 0
            if j not in groups and j in central:
                shift = d if x == 0 else -d if x == u[-1] else 0
            if shift:
                signs[j].append(shift)
            delta.append(shift)
        assert delta[0] == 0
        mat = row_tensor(tuple(r), tuple(delta[1:]))
        if i in central:
            tables[i] = mat
        else:
            moment = sum(val for (a,b,c,f), val in mat.items() if a+b == c+f)
            assert moment > 0
            multipliers *= moment
    assert all(sorted(v) == [-d,d] for v in signs.values())
    for j, rows in groups.items():
        private = [(i+x) % e for i in rows for x in u if (i+x) % e != j]
        assert len(set(private)) == 12 and not set(private).intersection(chosen)
        moment = contract([tables[i] for i in rows])
        assert moment > 0
        multipliers *= moment
    rhs = ((1 << (2*p)) * RADIUS**(24*e) * WEIGHT**(3*e)
           * math.prod(radius)**8)
    assert multipliers < rhs
    return (rhs // multipliers).bit_length()-1


def group_rows():
    keys = []
    savings = []
    strides = [1,11,1,23,17,11]
    for row in input_rows("groups.csv"):
        fields = [row[k] for k in ("p","a","b","c","sign")]
        key = tuple(map(int, fields))
        radii = [int(row["R"+str(i)]) for i in range(4)]
        e, stride = int(row["e"]), strides[len(keys)]
        u = compression(key, e)
        differences = {(x-y) % e for x in u for y in u}
        greedy = []
        for m in range(e):
            j = m*stride % e
            if all((j-i) % e not in differences for i in greedy):
                greedy.append(j)
        assert sorted(greedy) == list(map(int, row["selected"].split()))
        savings.append(grouped(key, e, int(row["d"]), radii, sorted(greedy)))
        keys.append(key)
    assert len(keys) == 6 and keys == sorted(set(keys))
    assert savings == [8, 9, 1, 24, 24, 3]
    print("Grouped fourth moments", len(keys), "integer margins", savings)
    return set(keys)


if __name__ == "__main__":
    universal()
    scalar_keys = scalar_rows()
    group_keys = group_rows()
    assert not scalar_keys.intersection(group_keys)
    assert cover() == scalar_keys | group_keys
    print("PASS")
