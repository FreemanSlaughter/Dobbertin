"""Independent finite-band cover adapted from Babb and Gemini 115bc3a.
The original verify.py has SHA256
6ecebc2dc9abcaaf3bbc5289ccbc0041d62899643d5b90802779e7c61dc5bb78.
We use LOW1447, HIGH1471, and omit the continuous extension beyond HIGH.
"""
from pathlib import Path

ROOT = Path(__file__).resolve().parent
from collections import defaultdict
from functools import lru_cache
from itertools import product
import math,csv
K=4096
B=1<<40
Q=1099325578240
CAP=16*K
H=200
LOW=1447
HIGH=1471
if not __debug__:raise SystemExit('Enable assertions.')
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
            pass
        else:
            assert d < 18
            for a, b, c in offsets:
                visit(p, d+1, 2*x+a, 2*y+b, 2*z+c, w)

    visit(LOW, 0, 0, 0, 0, 3)
    print('Cubes',sum(s[0] for s in summaries.values()),'prime points',count,'remaining signs',len(remaining),flush=True)
    import json
    assert [list((*k,*s)) for k,s in sorted(summaries.items())] == json.loads((ROOT / 'cover1447.json').read_text())
    assert sum(s[0] for s in summaries.values()) == 11858377
    assert count == 79065 and len(remaining) == 1721
    return remaining



if __name__=='__main__':
 remaining=cover()
 with (ROOT / 'uniform1447.csv').open() as stream:
  data=list(csv.reader(stream))
 assert data.pop(0)==['p','a','b','c','sign']
 assert [list(k) for k in sorted(remaining)]==[list(map(int,row)) for row in data]
