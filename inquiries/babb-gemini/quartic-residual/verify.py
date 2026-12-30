#!/usr/bin/env python3
"""Check the saved partial sweep. Individual searches remain open.

Adapts the chamber and scalar routines of quartic-prime-sharpening,
with the coefficient expansion of quartic-ruled."""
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
LOW = 997
HIGH = 1201


def input_rows(name):
    opener = gzip.open if name.endswith(".gz") else open
    with opener(ROOT / name, "rt", newline="", encoding="ascii") as fh:
        yield from csv.DictReader(fh)


@lru_cache(None)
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
    assert count == 28044199 and len(remaining) == 2948643
    assert sum(s[0] for s in summaries.values()) == 19555321
    return sorted(remaining)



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
    assert len(keys) == 55815 and keys == sorted(set(keys))
    print("Scalar fourth moments", len(keys))
    return set(keys)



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
    values = {}
    for key, count in WORDS.items():
        scale = prod(w**j for w,j in zip(weights,key))
        if sum(key) >= 2:
            # Count words whose last letter comes from a positive slot.
            m = sum(key)
            numerator = count * (m-key[3])
            assert numerator % m == 0
            count = numerator // m
        den = h**max(0, sum(key)-2)
        assert scale % den == 0
        values[key] = count * (scale // den)
    return values


@lru_cache(None)
def raw(weights):
    coeff = coefficients(weights)
    data = []
    for n,r,u,v in IDX:
        row = []
        for h,g in product(range(3),repeat=2):
            k = 2-h-n-r
            row.append(coeff.get((k,g,u,v),0))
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


def local_data(matrices):
    assert len(matrices) == 3
    inc = []
    det = 1
    for G in matrices:
        H, d2 = inverse_numerator(G)
        inc.append(H)
        det *= d2
    high = mult(transpose(matrices[0]),matrices[0])
    def norm(weights):
        transfer = step(high,raw(weights),inc[1:]+matrices[1:])
        return terminal(transfer,inc[0])
    return det, norm


def singleton(e, slots, diffs, matrices):
    assert min(diffs) > 0
    types = Counter(tuple(1 << ((i+u)//e) for u in slots) for i in range(e))
    det, norm = local_data(matrices)
    return det**e, prod(norm(w)**c for w,c in types.items())


def log_upper(num, den):
    """Ceiling in units of 2^(-16), using upward rounding throughout."""
    assert num > 0 and den > 0
    j = num.bit_length()-den.bit_length()
    if num << max(-j,0) < den << max(j,0):
        j -= 1
    size = 1 << 96
    num <<= max(-j,0)
    den <<= max(j,0)
    assert den <= num < 2*den
    x = -(-num*size//den)
    for _ in range(16):
        assert size <= x <= 2*size
        x = (x*x+size-1)//size
        j *= 2
        if x >= 2*size:
            x = (x+1)//2
            j += 1
    assert size <= x <= 2*size
    return j+int(x>size)


def unflatten(flat):
    assert len(flat)%9 == 0
    return [[flat[j:j+3] for j in range(i,i+9,3)]
            for i in range(0,len(flat),9)]


def catalog():
    prices = defaultdict(list)
    for row in input_rows("catalog.csv"):
        data = tuple(map(int,row.values()))
        assert len(data) == 37
        d, order, costs = data[:3], data[3:6], data[6:10]
        assert sorted(order) == [0,1,2] and 6>d[0]>=d[1]>=d[2]>=0
        det, norm = local_data(unflatten(data[10:]))
        weights = [1<<q for q in d] + [1]
        for j, upper in enumerate(costs):
            assert log_upper(norm(tuple(weights)),det) <= upper
            if j < 3:
                weights[order[j]] *= 2
        prices[d,order].append(costs)
    assert len(prices) == 216 and all(len(l)==5 for l in prices.values())
    print("Checked", 5*len(prices), "shared matrix triples")
    return prices


def catalog_rows(initial):
    prices = catalog()
    next_pos = 0
    other = set()
    for row in input_rows("choices.csv.gz"):
        assert int(row["first"]) == next_pos
        multipliers = bytes.fromhex(row["multipliers"])
        assert len(multipliers) == min(1024,len(initial)-next_pos)
        for e in multipliers:
            key = initial[next_pos]
            next_pos += 1
            if not e:
                other.add(key)
                continue
            assert 2 <= e <= H
            _,a,b,s = compression(key,e)
            d = (s//e,b//e,a//e)
            residues = (s%e,b%e,a%e)
            assert residues[0] not in (0,residues[1],residues[2])
            order = tuple(sorted(range(3),key=residues.__getitem__,reverse=True))
            x,y,z = (residues[i] for i in order)
            assert any((e-x)*r+(x-y)*t+(y-z)*u+z*v < key[0]*65536
                       for r,t,u,v in prices[d,order]), (key,e)
    assert next_pos == len(initial) == 2948643 and len(other) == 105410
    print("Shared comparisons", len(initial)-len(other), "remainder", len(other))
    return other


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
            Q = step(Q,raw(weights),[inc[i,1],inc[i,2],out[i,1],out[i,2]])
        value *= terminal(Q,inc[group[0],0])
    return det, value


def gauge_rows():
    """Experimental checker for future integer bases, outside the snapshot."""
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
            kind = "single"
            assert not scale
            det,value = singleton(e,slots,diffs,matrices)
        assert value < det << key[0], (key,e)
        ratio = ((det*10**6) << key[0])//value
        if kind not in worst or ratio < worst[kind][0]:
            worst[kind] = (ratio,key,e)
        totals[kind] += 1
    assert keys == sorted(set(keys))
    print("Basis cases",dict(totals))
    for k in sorted(worst):
        print(k,"minimum ratio in parts per million, case, e",worst[k])
    return set(keys)


def verify():
    remaining = catalog_rows(cover())
    scalar_cases = scalar_rows()
    pending = []
    for row in input_rows("pending.csv.gz"):
        assert tuple(row) == ("p", "a", "b", "c", "sign")
        pending.append(tuple(map(int, row.values())))
    assert pending == sorted(set(pending)) and len(pending) == 49595
    assert not scalar_cases.intersection(pending)
    assert remaining == scalar_cases.union(pending)
    print("Partial sweep only.", len(pending), "individual cases pending.")


if __name__ == "__main__":
    verify()
