#!/usr/bin/env python3
"""Exact forward verification of both geometric sign comparisons."""
import csv
import gzip
import sys
from collections import Counter
from fractions import Fraction
from itertools import product
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Use Python without -O. The verifier uses assertions.")
sys.setrecursionlimit(20000)
HERE = Path(__file__).resolve().parent


def expected(q):
    """Find the last candidate exponent by bisection and move backwards."""
    for d in range(3, 2048, 2):
        for c in range(d+1, 2*d):
            if c % q:
                continue
            # (1+(c-d)/d)^ceil(d/(c-d)) > 2.
            lo, hi = 0, (q//2)*(-(-d//(c-d)))
            while lo+1 < hi:
                mid = (lo+hi)//2
                if c**mid < q*d**mid:
                    lo = mid
                else:
                    hi = mid
            for j in range(lo, 0, -1):
                m = d**j
                e = q*d*m-c**(j+1)
                if e > q*m:
                    break
                if e >= -q*m:
                    assert e != 0 and c**j < q*m < 2*c**j
                    yield (q, c, d, j), e


def odd(n, a):
    """Binomial parity via factorial valuations, including negative n."""
    if n < 0:
        n = a-n-1
    return n >= a >= 0 and n.bit_count() == a.bit_count()+(n-a).bit_count()


def forward(q, c, d, j, e, eps):
    """Start with the closing weight and traverse rows in path order."""
    m = d**j
    s = [m]
    for _ in range(j):
        s.append(s[-1]*c//d)
    jumps = [y-x for x, y in zip(s, s[1:]+[q*m])]
    assert all(x > h > 0 for x, h in zip(s, jumps))
    kappa = gcd(c, 1 << c.bit_length())
    stack = []

    def permitted(n, a, t):
        if a == -1:
            return t >= kappa-1
        return bool(t) or odd(eps*n-1, a)

    def visit(i, w, left):
        if i == j:
            t = c*end+last-w
            if t >= 0 and t*s[j] == left and permitted(end, last, t):
                yield tuple(stack+[(end, last, t)])
            return
        for t in range(1+(left+jumps[i])//s[i]):
            v = w+t
            budget = left-t*s[i]
            top = budget//jumps[i]
            for n in range(-((top-v)//c), (v+1)//c+1):
                a = v-c*n
                if permitted(n, a, t):
                    stack.append((n, a, t))
                    yield from visit(i+1, d*n+a, budget-a*jumps[i])
                    stack.pop()

    for k in range(1, q*m//abs(e)+1):
        end = k if e > 0 else -k
        budget = q*m-e*end
        for last in range(-1, budget//jumps[j]+1):
            rest = budget-jumps[j]*last
            if rest < s[j] and not permitted(end, last, 0):
                continue
            yield from visit(0, q*(d*end+last-1), rest)


def special(records, eps):
    """Use Lemma 4 to check every exceptional monomial at (q,C,D,j)=(4,8,5,2)."""
    rows = []
    for terms in records:
        assert sorted(v[2] for v in terms) == [0, 0, 1]
        i, = [h for h in range(3) if terms[h][2]]
        n, a, _ = terms[i]
        t = tuple(-v[0] for v in terms)
        if eps == 1:
            val = (((n+1)*odd(n-1, a-1))+odd(n-1, a-2)) % 2
        else:
            val = ((n+1)*odd(-n-2, a-1)) % 2
        rows.append((t, i, a, val))
    assert sorted(rows) == [
        ((3, 2, 1), 1, 2, 0), ((3, 2, 1), 2, 0, 0),
        ((5, 3, 2), 0, 1, 0), ((5, 3, 2), 1, 0, 0),
        ((8, 5, 3), 1, 1, 0), ((8, 5, 3), 2, 0, 0),
        ((13, 8, 5), 0, 1, 0), ((13, 8, 5), 1, 0, 0),
    ]


def verify_grid():
    loaded = {}
    with gzip.open(HERE/"records.csv.gz", "rt", encoding="ascii", newline="") as stream:
        entries = csv.reader(stream)
        assert next(entries) == "q,C,D,j,sign,depth,forward,reverse".split(",")
        for row in entries:
            key = tuple(map(int, row[:4]))
            assert len(row) == 8 and key not in loaded
            loaded[key] = tuple(row[4:])
    for q in (2, 4):
        counts = Counter()
        longest = deepest = 0
        for key, e in expected(q):
            _, c, d, j = key
            sign, depth, f, r = loaded.pop(key)
            assert int(sign) == (1 if e > 0 else -1)
            assert int(depth) == q*d**j//abs(e)
            longest = max(longest, j)
            deepest = max(deepest, int(depth))
            counts[f, r] += 1
            if q == 2 and j == 1 and abs(e) == 2:
                assert f == "P" and r == "-" and gcd(c, d) == 1
                continue
            for eps, number in ((1, f), (-1, r)):
                if eps < 0 and (j == 1 or (q == 4 and j % 2)):
                    assert number == "-"
                    continue
                terms = list(forward(*key, e, eps))
                assert number == str(len(terms))
                if key == (4, 8, 5, 2):
                    special(terms, eps)
                elif c == d+1 and e < 0 and eps > 0:
                    assert terms == [tuple([(0, 0, 0)]*j+[(-1, d+1, 0)])]
                else:
                    assert not terms
        if q == 2:
            assert (longest, deepest) == (1419, 47047)
            assert counts == {("0", "0"): 6041, ("1", "0"): 1023,
                              ("0", "-"): 717, ("P", "-"): 8}
        else:
            assert (longest, deepest) == (2838, 1593)
            assert counts == {("0", "0"): 1860, ("0", "-"): 1707, ("1", "0"): 257,
                              ("1", "-"): 255, ("8", "8"): 1}
        print("q", q, sum(counts.values()), "rows with maxima", longest, deepest,
              "and counts", dict(counts), flush=True)
    assert not loaded


def norm_table():
    """Relax the budget by rational intervals, then use explicit degree 2,3 norms."""
    for q, r, lo, hi, expected_counts in (
        (2, 2, 141, 142, (19, 4, 1)),
        (2, 3, 125, 127, (87, 5, 31)),
        (4, 3, 158, 160, (36, 4, 43)),
    ):
        l, h = Fraction(lo, 100), Fraction(hi, 100)
        assert l**r < q*Fraction(2047, 2048) and h**r > q*Fraction(2049, 2048)
        terms = []
        for i in range(r):
            low = l**i*(l-1) if i+1 < r else q-h**i
            high = h**i*(h-1) if i+1 < r else q-l**i
            assert 0 < low <= high < q-1
            options = []
            for a in range(-1, 1+int(q/low)):
                for t in range(q+1):
                    if a == -1 and t < q-1:
                        continue
                    if not i and (a-t) % q:
                        continue
                    cost = t*l**i+a*(high if a < 0 else low)
                    assert cost >= 0
                    if cost < q:
                        options.append((a, t, cost))
            terms.append(options)
        norms = []
        for arr in product(*terms):
            if sum(v[2] for v in arr) >= q:
                continue
            p = [-q]+[0]*(r-1)
            for i, (a, t, _) in enumerate(arr):
                p[i] += t-a
                p[(i+1) % r] += a*(q if i+1 == r else 1)
            if r == 2:
                x, y = p
                norms.append(abs(x*x-q*y*y))
            else:
                x, y, z = p
                norms.append(abs(x**3+q*y**3+q**2*z**3-3*q*x*y*z))
        counts = len(norms), norms.count(0), max(n//(n & -n) for n in norms if n)
        assert counts == expected_counts
        print("Norm test", q, r, counts)
    assert (2*172)**2//2 == 59168 and 62**2 == 3844
    for q, bound, minimum in ((2, 62, 1450), (4, 172, 13967)):
        least = 10**30
        for d in range(2049, 59169, 2):
            x = q*d**3
            c, top = d, 2*d
            while top > c+1:
                m = (c+top)//2
                if m**3 < x:
                    c = m
                else:
                    top = m
            least = min(least, x-c**3, top**3-x)
        assert least == minimum > bound
    print("Cubic windows passed.")


if __name__ == "__main__":
    norm_table()
    verify_grid()
