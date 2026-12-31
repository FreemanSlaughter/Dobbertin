"""Exact census of Mythos's (a,j,ell)=(9,3,2) specializations over GF(4096)."""
from collections import Counter
from random import Random

from closing import closing_poly
from gf2poly import Field


def degrees(F, poly):
    if not poly:
        raise ValueError("zero polynomial")
    rad, sqf = F.squarefree_part(poly)
    return len(poly)-1, sqf, tuple(F.ddf_degrees(rad))


def brute(F, poly):
    return sum(F.peval(poly, x) == 0 for x in range(F.q))


def first_samples(F):
    """The earlier 240 trials, with the same seed and sampling order."""
    rng = Random(7)
    hist = Counter()
    for _ in range(1000):
        s, t = rng.randrange(2, F.q), rng.randrange(2, F.q)
        if t in (s, s ^ 1):
            continue
        c = closing_poly(F, 9, 3, 2, s, t, [])
        if c:
            d, sqf, pat = degrees(F, c)
            assert pat.count(1) == brute(F, c)
            hist[d, sqf, pat] += 1
        if hist.total() == 240:
            break
    return hist


class ProjectiveRoots:
    """Count affine roots of aX^9+bX^8+cX+d by iterating X^8=(cX+d)/(aX+b)."""

    def __init__(self, F):
        assert F.r == 12
        self.F = F
        self.frob = [F.pw(i, 8) for i in range(F.q)]
        self.as_root = {F.mul(i, i) ^ i: i for i in range(F.q)}

    def count(self, a, b, c, d):
        """Called for invertible matrices only."""
        m, f = self.F.mul, self.frob
        # Iterate M^(8^3) M^(8^2) M^8 M. Use coefficients in order (a,b,c,d).
        A, B, C, D = a, b, c, d
        for _ in range(3):
            A, B, C, D = (m(f[A], c)^m(f[B], a), m(f[A], d)^m(f[B], b),
                          m(f[C], c)^m(f[D], a), m(f[C], d)^m(f[D], b))
        B ^= C
        # Finite fixed points satisfy AX^2+BX+D=0.
        if not A:
            if not B:
                return 0 if D else 9-int(a == 0)
            candidates = [self.F.div(D, B)]
        elif not B:
            candidates = [self.F.pw(self.F.div(D, A), self.F.q//2)]
        else:
            u = self.as_root.get(self.F.div(m(A, D), m(B, B)))
            if u is None:
                return 0
            z = self.F.div(B, A)
            candidates = [m(u, z), m(u ^ 1, z)]
        return sum(m(f[x], m(a, x)^b) == (m(c, x)^d) for x in candidates)


def all_pairs(F):
    """Use exchange, translations and simultaneous squaring to reduce the pair count."""
    count_roots = ProjectiveRoots(F).count
    h = [F.pw(x, 9)^F.pw(x^1, 9) for x in range(F.q)]
    square = [(F.pw(x, 2) & ~1) for x in range(F.q)]
    seen = bytearray(F.q * F.q // 4)
    hist = Counter()
    cross = 0
    for s in range(2, F.q, 2):
        for t in range(2, s, 2):
            i = (s >> 1) * (F.q >> 1) + (t >> 1)
            if seen[i]:
                continue
            x, y, weight = s, t, 0
            while not seen[i]:
                seen[i] = 1
                weight += 8
                x, y = square[x], square[y]
                if x < y:
                    x, y = y, x
                i = (x >> 1) * (F.q >> 1) + (y >> 1)
            assert (x, y) == (s, t)
            if not h[s] or not h[t]:
                hist["excluded", 0, 0] += weight
                continue
            poly = closing_poly(F, 9, 3, 2, s, t, [])
            assert poly and not any(poly[2:8])
            d, c, *_, b, a = poly + [0]*(10-len(poly))
            deg = len(poly) - 1
            if F.mul(a, d) == F.mul(b, c):
                _, sqf, pat = degrees(F, poly)
                roots = pat.count(1)
            else:
                sqf, roots = True, count_roots(a, b, c, d)
                if cross < 300 or (s*F.q+t) % 997 == 0:
                    _, actual_sqf, pat = degrees(F, poly)
                    assert sqf == actual_sqf and roots == pat.count(1)
                    cross += 1
            hist['squarefree' if sqf else 'repeated', deg, roots] += weight
    assert hist.total() == (F.q-2)*(F.q-4)
    print("Additional cross-checks against distinct-degree factorization", cross)
    return hist


def direct_incidence(F):
    """Count all roots again by matching both row values, without polynomials."""
    g = [F.pw(x ^ 1, 9) for x in range(F.q)]
    h = [g[x] ^ g[x ^ 1] for x in range(F.q)]
    m = F.mul
    hits = bytearray(F.q**2)
    total = 0
    for s in range(2, F.q, 2):
        if h[s] == 0:
            continue
        u = F.pw(s, 8)
        for x in range(F.q):
            key = (g[s] ^ m(x, h[s])) * F.q + (g[x] ^ m(u, h[x]))
            total += 8*hits[key]
            hits[key] += 1
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    F = Field(12)
    for s, t, pattern in [(2003, 2943, (1, 1, 7)), (1852, 1959, (9,))]:
        poly = closing_poly(F, 9, 3, 2, s, t, [])
        assert degrees(F, poly) == (9, True, pattern)
        assert brute(F, poly) == pattern.count(1)
        print("Galois group witness", s, t, pattern)
    sample = first_samples(F)
    print("Seed 7, 240 accepted trials (degree, squarefree, degree pattern)")
    for key in sorted(sample):
        print(key, sample[key])
    assert sum(k[2].count(1)*v for k,v in sample.items()) == 427
    print("All ordered pairs (type, degree, affine roots)")
    counts = all_pairs(F)
    for key in sorted(counts):
        print(key, counts[key])
    assert counts == {("excluded", 0, 0): 65424, ("repeated", 9, 2): 3552,
                      ("squarefree", 8, 0): 21504, ("squarefree", 8, 8): 35000,
                      ("squarefree", 9, 0): 5665568, ("squarefree", 9, 1): 1422048,
                      ("squarefree", 9, 2): 8750688, ("squarefree", 9, 9): 788864}
    roots = sum(k[2]*v for k, v in counts.items() if k[:2] == ("squarefree", 9))
    total = sum(v for k, v in counts.items() if k[:2] == ("squarefree", 9))
    assert roots == 26023200 and total == 16627168
    all_roots = sum(k[2]*v for k, v in counts.items())
    assert all_roots == direct_incidence(F) == 26310304
    print("Independent count by matching both rows", all_roots)
    print("Mean on full-degree squarefree cases", roots, "/", total, "=", roots/total)
