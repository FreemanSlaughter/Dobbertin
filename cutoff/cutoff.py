"""Exact size threshold and number field test for a normalized P/Q."""
import argparse
from functools import lru_cache
import json
from math import comb


class Ring:
    """Power basis with theta**ell=2. Vectors are tuples of integers."""
    def __init__(self, ell):
        if type(ell) != int or ell < 1:
            raise ValueError("ell must be a positive integer")
        self.ell = ell
        self.one = self.pack([(0, 1)])

    def pack(self, terms):
        coeff = [0] * self.ell
        for i, c in terms:
            shift, j = divmod(i, self.ell)
            coeff[j] += c << shift
        return tuple(coeff)

    def parse(self, coefficients):
        if (not isinstance(coefficients, list) or not coefficients
                or any(type(c) != int for c in coefficients)
                or coefficients[0] % 2 != 1):
            raise ValueError("Need integer coefficient lists with odd constant terms")
        return self.pack(enumerate(coefficients))

    @staticmethod
    def minus(x, y):
        return tuple(a-b for a, b in zip(x, y))

    def times(self, x, y):
        return self.pack((i+j, a*b) for i, a in enumerate(x) if a
                         for j, b in enumerate(y) if b)

    def norm_sq(self, x):
        return self.pack((2*i, c*c) for i, c in enumerate(x) if c)

    @lru_cache(None)
    def sign(self, x):
        if not any(x):
            return 0
        # A nonzero reduced polynomial cannot vanish at theta by Eisenstein.
        # Bound each positive and negative term using dyadic endpoints.
        lo, den = 1, 1
        while True:
            lower = upper = 0
            scale = 1
            for c in reversed(x):
                lower = lower * (lo if lower >= 0 else lo+1) + c * scale
                upper = upper * (lo+1 if upper >= 0 else lo) + c * scale
                scale *= den
            if lower > 0:
                return 1
            if upper < 0:
                return -1
            mid = 2*lo+1
            den *= 2
            lo = mid if mid**self.ell <= 2 * den**self.ell else mid-1

    def threshold(self, Y2, k):
        # (1+Y)^k = E + O*Y, with E and O positive in the ring.
        powers = [self.one]
        for _ in range(k // 2):
            powers.append(self.times(powers[-1], Y2))

        def parity_sum(parity):
            return tuple(sum(comb(k,j) * powers[j//2][i]
                             for j in range(parity, k+1, 2))
                         for i in range(self.ell))

        E, O = parity_sum(0), parity_sum(1)
        odd_sq = self.times(self.times(O, O), Y2)

        def above(n):
            x = self.minus(self.pack([(n,1)]), E)
            return (self.sign(x) > 0
                    and self.sign(self.minus(self.times(x,x), odd_sq)) > 0)

        lo, hi = 0, 1
        while not above(hi):
            hi *= 2
        while hi-lo > 1:
            mid = (hi+lo)//2
            if above(mid):
                hi = mid
            else:
                lo = mid
        return hi


def report(ell, P, Q, pair=None):
    ring = Ring(ell)
    p, q = ring.parse(P), ring.parse(Q)
    if p == q:
        raise ValueError("The polynomial values must be distinct")
    a, b = (p, q) if pair is None else tuple(ring.parse(v) for v in pair)
    if ring.times(p,b) != ring.times(q,a):
        raise ValueError("Alternative pair has a different ratio")
    j = min(i + ell*((c & -c).bit_length()-1)
            for i, c in enumerate(ring.minus(a,b)) if c)
    table = {
        'Gold': [(0, 1), (j, 1)],
        'Kasami': [(0, 1), (j, -1), (2*j, 1)],
        'Inverse': [(0,-1)]
    }
    if ell % 2 == 0:
        table['Welch'] = [(0,1), (ell//2,3)]
    if ell % 4 == 0:
        table['Niho'] = [(0,1), (ell//4,1), (ell//2,-1)]
    matches = []
    for label, terms in table.items():
        val = ring.pack(terms)
        if ring.times(b, val) == a:
            matches.append([label, 'P/Q'])
        elif ring.times(a, val) == b:
            matches.append([label, 'Q/P'])
    y2 = ring.pack([(0,4)])
    for x in [a,b]:
        z = ring.norm_sq(x)
        if ring.sign(ring.minus(z, y2)) > 0:
            y2 = z
    out = dict(ell=ell, index=j, matches=matches,
               inclusive_bound=ring.threshold(y2,4))
    if not matches:
        s = max(i for v in (P,Q) for i, x in enumerate(v) if x)
        H = max(sum(map(abs,v)) for v in (P,Q))
        t = s + ell + (H**ell-1).bit_length()
        out['conditional_prime_interval_open_left'] = [4*t,8*t]
    return out


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('ell', type=int)
    parser.add_argument('P', type=json.loads)
    parser.add_argument('Q', type=json.loads)
    parser.add_argument('--pair', type=json.loads,
                        help='optional pair of alternate coefficient lists')
    args = parser.parse_args()
    print(json.dumps(report(args.ell, args.P, args.Q, args.pair), indent=2))
