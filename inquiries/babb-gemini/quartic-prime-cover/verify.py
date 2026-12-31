#!/usr/bin/env python3
"""Exact tensor contractions and finite chamber tests.

Adapts the chamber and scalar routines of quartic-prime-sharpening,
with the coefficient expansion of quartic-marked."""
import csv
import gzip
import math
from math import comb, factorial, prod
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
LOW = 1291
HIGH = 1409


def input_rows(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(ROOT / name, "rt", newline="", encoding="ascii") as fh:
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
    # At depth 11 a prime of this range has at most one numerator on
    # an axis, with no interior dyadic boundaries through a positive point.
    primes = [p for p in range(LOW, HIGH) if is_prime(p)]
    exact = [Widths(p, p, False) for p in primes]
    prime_sets = [0]*2048
    nums = [[None]*2048 for _ in primes]
    for i, p in enumerate(primes):
        assert p < 2048 and p % 2
        for a in range(1, p):
            k = 2048*a//p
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
                 ((LOW, range(12)),) for d in levels}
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
        if p == LOW and d == 11:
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
    assert count == 4610543 and len(remaining) == 59910
    assert sum(s[0] for s in summaries.values()) == 10778425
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
    for row in input_rows("moments.csv.gz"):
        data = tuple(map(int, row.values()))
        keys.append(data[:5])
        scalar(data[:5], *data[5:])
    assert len(keys) == 57730 and keys == sorted(set(keys))
    print("Scalar fourth moments", len(keys))
    return set(keys)



KNOWN = {(1367, 15, 408, 526, -1), (1291, 13, 264, 420, 1)}
IDX = list(product(range(3), repeat=4))
I = ((1,0,0), (0,1,0), (0,0,1))


def transpose(A):
    return tuple(zip(*A))


def mult(A, B):
    Bt = transpose(B)
    return tuple(tuple(a*d+b*e+c*f for d,e,f in Bt) for a,b,c in A)


def inverse_numerator(G):
    def cross(x, y):
        a,b,c = x
        d,e,f = y
        return (b*f-c*e, c*d-a*f, a*e-b*d)
    x,y,z = G
    H = (cross(y,z), cross(z,x), cross(x,y))
    M = mult(G, transpose(H))
    d = M[0][0]
    assert d and M == tuple(tuple(d*x for x in r) for r in I)
    return H, d*d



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


@lru_cache(None)
def coefficients(weights):
    h = weights[2]
    assert weights[3] == 1 and all(t%h==0 for t in weights[:3])
    # Numerator as an explicit polynomial in V and z. The reciprocal
    # denominator is (1-V)^(-3) (1-z)^(-1).
    numerator = [
        (0,1,1), (1,0,h), (1,1,h-3), (2,0,h*(h-3)),
        (1,2,1), (2,1,h+1), (3,0,1), (3,1,-1),
    ]
    values = {}
    for key in IDX:
        k, r = sum(key[:3]), key[3]
        value = sum(v*comb(k-u+2,2) for u,j,v in numerator if k>=u and r>=j)
        count = factorial(k)//prod(factorial(i) for i in key[:3])
        scale = prod((w//h)**j for w,j in zip(weights[:3],key[:3]))
        values[key] = value*count*scale
    return values



@lru_cache(None)
def raw(weights, coincide):
    coeff = coefficients(weights)
    if coincide:
        merged = Counter()
        for (k,g,u,v), w in coeff.items():
            merged[k+v,g,u,0] += w
        coeff = merged
    data = []
    for n,r,u,v in IDX:
        if coincide and (r or v):
            data.append([0]*9)
            continue
        row = []
        for h,g in product(range(3),repeat=2):
            k = 2-h-n-r
            row.append(coeff.get((k,g,u,v),0)-coeff.get((k-1,g,u,v),0))
        data.append(row)
    return data


def step(Q, entries, bases):
    # Mix each of the four exterior indices in sequence.
    data = entries.copy()
    stride = 81
    for G in bases:
        stride //= 3
        for start in range(0,81,3*stride):
            for j in range(start,start+stride):
                triples = list(zip(data[j],data[j+stride],data[j+2*stride]))
                for h,(a,b,c) in enumerate(G):
                    data[j+h*stride] = [x*a+y*b+z*c for x,y,z in triples]
    # Contract a square and sum over exterior indices.
    R = [[0]*3 for _ in range(3)]
    for v in data:
        M = [v[:3], v[3:6], v[6:]]
        H = mult(mult(M,Q),transpose(M))
        for i in range(3):
            R[i][0] += H[i][0]
            R[i][1] += H[i][1]
            R[i][2] += H[i][2]
    return R


def terminal(norm, matrix):
    K = mult(mult(matrix,norm),transpose(matrix))
    result = sum(K[i][i] for i in range(3))
    assert result > 0
    return result


def singleton(e, slots, diffs, matrices):
    coincidence = (diffs[-1] == 0)
    assert diffs[0] and diffs[1] and len(set(diffs)) == 3
    assert len(matrices) == 3-int(coincidence)
    inc = []
    det = 1
    for G in matrices:
        H, d2 = inverse_numerator(G)
        inc.append(H)
        det *= d2
    if coincidence:
        inc.append(I)
        matrices.append(I)
    high = mult(transpose(matrices[0]),matrices[0])
    types = Counter(tuple(1 << ((i+u)//e) for u in slots) for i in range(e))
    value = 1
    for weights, count in types.items():
        transfer = step(high,raw(weights,coincidence),inc[1:]+matrices[1:])
        value *= terminal(transfer,inc[0])**count
    return det**e, value


def paths(e, slots, diffs, classes, scale, matrices):
    assert len(set(diffs)) == 3 and min(diffs) > 0
    assert 1 <= classes <= e and len(matrices) == 3*classes
    assert 0 <= scale <= 32
    groups = chains(e,*diffs)
    ends = [g[-1] for g in groups]
    inc, out = {}, {}
    det = 1
    for j, u in enumerate(slots[1:]):
        for i in (ends if j == 0 else range(e)):
            template = matrices[j*classes+i*classes//e]
            col = (i+u) % e
            R = theta_powers(e,col) >> 20
            assert R**e <= 1 << (12*e+col) < (R+1)**e
            H = 1 << (12+scale)
            G = [[a*H*H,b*H*R,c*R*R] for a,b,c in template]
            F,d2 = inverse_numerator(G)
            out[i,j] = G
            inc[(i-diffs[j])%e,j] = F
            det *= d2
    value = 1
    for group in groups:
        top = out[group[-1],0]
        Q = mult(transpose(top),top)
        for i in reversed(group):
            weights = tuple(1 << ((i+u)//e) for u in slots)
            Q = step(Q,raw(weights,False),[inc[i,1],inc[i,2],out[i,1],out[i,2]])
        value *= terminal(Q,inc[group[0],0])
    return det, value


def gauge_rows():
    keys = []
    totals = Counter()
    worst = {}
    for row in input_rows("bases.csv.gz"):
        fields = list(row.values())
        assert len(fields) == 9
        key = tuple(map(int,fields[:5]))
        keys.append(key)
        e, classes, scale = map(int,fields[5:8])
        assert e >= 2
        slots = tuple(reversed(compression(key,e)))
        diffs = tuple((slots[0]-u)%e for u in slots[1:])
        flat = list(map(int,fields[8].split()))
        assert len(flat)%9 == 0
        matrices = [[flat[j:j+3] for j in range(i,i+9,3)]
                    for i in range(0,len(flat),9)]
        if classes:
            kind = "paths"
            det,value = paths(e,slots,diffs,classes,scale,matrices)
        else:
            kind = "repeated" if not diffs[-1] else "single"
            assert not scale
            det,value = singleton(e,slots,diffs,matrices)
        assert value < det << key[0], (key,e)
        ratio = ((det*10**6) << key[0])//value
        if kind not in worst or ratio < worst[kind][0]:
            worst[kind] = (ratio,key,e)
        totals[kind] += 1
    assert {k:v[0] for k,v in worst.items()} == {"single":2090853, "repeated":2324295, "paths":1358552}
    assert totals == {"paths":34, "single":2142, "repeated":2}
    assert keys == sorted(set(keys))
    print("Basis cases",dict(totals))
    for k in sorted(worst):
        print(k,"minimum ratio in parts per million, case, e",worst[k])
    return set(keys)


def verify():
    remaining = cover()
    scalar_cases = scalar_rows()
    basis_cases = gauge_rows()
    assert not (basis_cases & scalar_cases)
    assert len(remaining) == len(scalar_cases)+len(basis_cases)+len(KNOWN)
    assert remaining == scalar_cases | basis_cases | KNOWN
    print("Range", LOW, "to", HIGH-1, "cleared using",len(KNOWN),"prior exclusions")


if __name__ == "__main__":
    verify()
