#!/usr/bin/env python3
"""Exact checks for Digital discrepancy. Run python3 -B verify.py, no dependencies."""

import csv
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, product
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Keep Python assertions enabled.")

HERE = Path(__file__).resolve().parent


def records(file, header):
    with (HERE / file).open(encoding="ascii", newline="") as f:
        rows = csv.reader(f)
        assert next(rows) == header.split()
        for row in rows:
            assert len(row) == len(header.split())
            yield tuple(map(int, row))


def sample(n):
    """Reproduce the first qualifying unit in the C++ stream."""
    mask = (1 << 64) - 1
    m = (1 << n) - 1
    state = 0x5A17EC4B00000000 + n

    def draw():
        nonlocal state
        state = (state + 0x9E3779B97F4A7C15) & mask
        z = (state ^ (state >> 30)) * 0xBF58476D1CE4E5B9 & mask
        z = (z ^ (z >> 27)) * 0x94D049BB133111EB & mask
        return z ^ (z >> 31)

    def accept(x):
        r = (x ^ (2*x % m)).bit_count() // 2
        return 3*n <= 8*x.bit_count() <= 4*n and n <= 6*r <= 2*n

    while True:
        d = sum(draw() << i for i in range(0, n, 64)) & m
        if accept(d) and gcd(d, m) == 1 and accept(pow(d, -1, m)):
            return d


def check_masks():
    rows = list(records("masks.csv", "n d j e wt_j wt_e score"))
    assert [r[0] for r in rows] == list(range(31, 258))
    for n, d, j, e, u, v, score in rows:
        m = (1 << n) - 1
        assert d == sample(n)
        assert 0 < j < m and e == (-d*j) % m and e
        assert (u, v) == (j.bit_count(), e.bit_count())
        assert score == u + v and 83*score <= 31*n
        assert min(u, v) <= 4 and 2*score <= n-1
    assert [n for n, *_, s in rows if 83*s == 31*n] == [249]
    assert Counter(min(r[-3:-1]) for r in rows) == {2: 2, 3: 16, 4: 209}
    assert rows[-1][-1] == 94
    print("227 sparse certificates verified, all dimensions 31 to 257")


# The Welch and Niho automata. Each state is a pair of short strings.
def automaton(name):
    welch = name == "Welch"
    width, delay, carry = ((3, 2, range(3)) if welch
                           else (2, 4, range(-1, 2)))
    states = list(product(product(range(2), repeat=width),
                          product(carry, repeat=delay)))
    index = {s: i for i, s in enumerate(states)}
    edges = []
    adj = defaultdict(list)
    for i, (xs, cs) in enumerate(states):
        for x, c in product(range(2), carry):
            y = (x + xs[0] + xs[1] + c - 2*cs[0] if welch
                 else x + xs[1] - xs[0] + cs[0] - 2*c)
            if y in (0, 1):
                j = index[(xs[1:] + (x,), cs[1:] + (c,))]
                edges.append((i, j, x, 1 + 2*(x-y)))
                adj[i].append(j)

    def reach(i):
        # Breadth-first search on (vertex, length parity).
        todo = [(i, 0)]
        seen = set(todo)
        for v, p in todo:
            for w in adj[v]:
                pair = (w, 1-p)
                if pair not in seen:
                    seen.add(pair)
                    todo.append(pair)
        return seen

    reachable = [reach(i) for i in range(len(states))]

    def path(i, j):
        return any((j, p) in reachable[i] for p in (0, 1))

    def cyclic(i, j):
        return path(i, j) and path(j, i)

    vertices = {i for i in range(len(states))
                if (i, 1) in reachable[i] and
                any(any(x) and cyclic(i, j) for j, (x, c) in enumerate(states)) and
                any(not all(x) and cyclic(i, j) for j, (x, c) in enumerate(states))}
    keep = [(i, j, x, w) for i, j, x, w in edges
            if i in vertices and j in vertices and cyclic(i, j)]
    counts = (len(states), len(edges), len(vertices), len(keep))
    assert counts == ((72, 144, 48, 96) if welch else (324, 648, 154, 308))

    potential = [0] * len(states)
    for _ in vertices:
        for i, j, x, w in keep:
            potential[j] = min(potential[j], potential[i] + w)
    reduced = [(i, j, x, w + potential[i] - potential[j]) for i, j, x, w in keep]
    assert all(cost >= 0 for _, _, _, cost in reduced)
    return len(vertices), reduced


def polys(name):
    # Polynomials in (length z, input weight X).
    if name == "Welch":
        den = {(0, 0): 1, (2, 1): -1, (4, 1): -1, (6, 2): 1, (8, 3): -1,
               (10, 4): 1, (12, 5): -1, (14, 6): 1, (16, 8): -1, (18, 9): 1}
        num = {(1, 0): 1, (1, 1): 1, (3, 2): -1, (5, 2): -2, (7, 3): 1,
               (9, 3): 1, (9, 4): -1, (11, 5): 1, (15, 7): 1,
               (17, 8): -1, (17, 9): -1, (19, 10): 1}
    else:
        den = {(0, 0): 1, (2, 0): -1, (4, 0): -1, (4, 1): -1,
               (6, 0): 1, (6, 1): 1}
        num = {(1, 0): 1, (1, 1): 1, (3, 0): -1, (5, 0): -1, (5, 1): -3,
               (7, 0): 1, (7, 1): 2, (7, 3): 1}
    return num, den


def check_language(name):
    size, edges = automaton(name)
    num, den = polys(name)
    # The trace of z A_1 (I-z A_0)^(-1) has both degrees at most size.
    stop = size + max(i for i, j in num.keys() | den.keys())
    zero = defaultdict(list)
    for i, j, x, cost in edges:
        if not cost:
            zero[i].append((j, x))
    terms = Counter()
    for src, target, x, cost in edges:
        if cost != 1:
            continue
        paths = Counter({(target, x): 1})
        for length in range(1, stop+1):
            nxt = Counter()
            for (u, a), count in paths.items():
                if u == src:
                    terms[length, a] += count
                for v, b in zero[u]:
                    nxt[v, a+b] += count
            paths = nxt
    result = Counter()
    for (length, a), value in terms.items():
        for (l, b), c in den.items():
            if length + l <= stop:
                result[length+l, a+b] += c * value
    assert {k: v for k, v in result.items() if v} == num
    print(name, "automaton verified, rational identity through degree", stop)
    return terms


def kasami(n, a):
    k = n // 2
    t = min(pow(2*a, -1, n), -pow(2*a, -1, n) % n)
    row = [Counter({t: 1}), Counter(), Counter()]
    for _ in range(k-t-1):
        u, v, w = row
        row = [u + v, Counter({i+1: c for i, c in (u+w).items()}),
               Counter({i+2: c for i, c in u.items()})]
    return sum(row, Counter())


def profile(n, d):
    m = (1 << n) - 1
    h = n//2 + 1
    out = Counter()
    for j in range(1, m):
        w = j.bit_count()
        ell = w + ((-d*j) % m).bit_count()
        assert ell >= h
        if ell == h:
            out[w] += 1
    assert out and all(z % n == 0 for z in out.values())
    return Counter({i: z//n for i, z in out.items()})


def check_profiles():
    languages = {name: check_language(name) for name in ("Welch", "Niho")}
    for n in range(3, 16, 2):
        m = (1 << n) - 1
        k = n//2
        for a in range(k+1):
            for b in range(a+1, k+1):
                d = ((1 << b) + 1) * pow((1 << a) + 1, -1, m) % m
                assert min(j.bit_count() + ((-d*j) % m).bit_count()
                           for j in range(1, m)) == (n+gcd(n, a, b))//2
        for a in range(1, k+1):
            if gcd(a, n) == 1:
                assert profile(n, (1 << a)+1) == {k: 1}
                d = (1 << (2*a)) - (1 << a) + 1
                assert profile(n, d) == kasami(n, a)
        for name, d in (("Welch", (1 << k) + 3),
                        ("Niho", (1 << k) + (1 << pow(-4, -1, n)) - 1)):
            assert gcd(m, d) == 1
            p = profile(n, d)
            assert p == {j: z for (i, j), z in languages[name].items() if i == n}
    print("Gold ratios and all four minimum profiles cross-checked through n = 15")


def primitive(n):
    q = 1 << n
    M = q - 1
    for f in range(q + 1, 2*q, 2):
        ex = []
        x = 1
        for _ in range(M):
            ex.append(x)
            x <<= 1
            if x >= q:
                x ^= f
            if x == 1:
                break
        if len(ex) == M:
            assert x == 1 and len(set(ex)) == M
            return f, ex
    raise AssertionError


def traces(f, n, b):
    """Teichmueller trace table, via squaring the roots then Newton sums."""
    P = 1 << b
    M = (1 << n) - 1
    c = [f >> i & 1 for i in range(n+1)]
    for _ in range(b-1):
        u = [0] * (n+1)
        for i in range(n+1):
            for j in range(i % 2, n+1, 2):
                u[(i+j)//2] += c[i] * c[j] * (-1)**(n+j)
        c = [v % P for v in u]
    assert c[n] == 1
    t = [n % P]
    for r in range(1, n):
        t.append((-r*c[n-r] - sum(c[n-i]*t[r-i] for i in range(1, r))) % P)
    terms = [(i, -c[n-i]) for i in range(1, n+1) if c[n-i]]
    for r in range(n, M+n):
        t.append(sum(v*t[r-i] for i, v in terms) % P)
    assert t[:n] == t[M:]
    return t[:M]


def gauss(n, b):
    """Normalized Gauss units from integer binomials alone."""
    P = 1 << b
    M = (1 << n) - 1
    t = P // 2
    pref = [1]
    for i in range(1, P+1):
        pref.append(pref[-1] * (i if i & 1 else 1) % P)

    @lru_cache(None)
    def fac(a):
        if not a:
            return 1
        return fac(a//2) * pref[a % P] * pow(pref[P], a//P, P) % P

    def choose(a, r):
        v = r.bit_count() + (a-r).bit_count() - a.bit_count()
        if v >= b:
            return 0
        return (fac(a) * pow(fac(r) * fac(a-r), -1, P) << v) % P

    @lru_cache(None)
    def h(a):
        a //= a & -a
        if a == 1:
            return 1
        v = a - 1
        top = t * (M-v)
        J = M * sum(choose(top, r) for r in range(t % M, top+1, M)) % P
        assert J & 1
        return h(v) * pow(J, -1, P) % P

    g1 = pow(h(M-1), -pow(n, -1, P//2), P)

    def g(a):
        return pow(g1, a.bit_count(), P) * h(a) % P

    assert g(1) * g(M-1) % P == 1
    return g


def orbits(n):
    M = (1 << n) - 1
    done = bytearray(M)
    reps = []
    for x in range(1, M):
        if done[x]:
            continue
        reps.append(x)
        a = x
        for _ in range(n):
            assert not done[a]
            done[a] = 1
            a = (a << 1) % M
        assert a == x
    assert n * len(reps) == M-1
    return reps


def phase(n, d, lam, b, t, reps, g):
    M = (1 << n) - 1
    P = 1 << b
    scale = pow(M, -1, P)
    terms = []
    for j in reps:
        e = (-d*j) % M
        level = j.bit_count() + e.bit_count() - lam
        assert level >= 0
        if level < b:
            terms.append((e, (scale * g(j) * g(e) << level) % P))
    assert any(c & 1 for e, c in terms)
    offset = pow(2, n-lam, P) * scale
    vals = [(offset + sum(c*t[(x*e) % M] for e, c in terms)) % P
            for x in [0] + reps]
    counts = Counter({0: 1})  # W(0)
    counts[vals[0]] += 1      # W(1)
    for z in vals[1:]:
        counts[z] += n
    assert sum(counts.values()) == M+1
    return vals, counts, len(terms)


def fwht(n, d, ex, lam, b, vals, reps):
    """Independent complete field transform, compared orbit by orbit."""
    M = (1 << n) - 1
    P = 1 << b
    tr = 0
    for i in range(n):
        v = 0
        for r in range(n):
            v ^= ex[(i << r) % M]
        assert v in (0, 1)
        tr |= v << i
    bit = [(x & tr).bit_count() % 2 for x in ex]
    W = [1] * (M+1)
    for i, x in enumerate(ex):
        W[x] = 1 - 2*bit[(d*i) % M]
    h = 1
    for _ in range(n):
        for a in range(0, M+1, 2*h):
            for i in range(a, a+h):
                u, v = W[i], W[i+h]
                W[i], W[i+h] = u+v, u-v
        h *= 2
    assert W[0] == 0 and sum(w*w for w in W) == (M+1)**2
    for x, value in zip([0]+reps, vals):
        pos = sum(bit[(x+i) % M] << i for i in range(n))
        assert W[pos] % (P << lam) == value << lam, (n, d, x, W[pos], value)
    return W


def first_counterexample():
    for n in (3, 5, 7, 9):
        m = (1 << n) - 1
        _, ex = primitive(n)
        bad = []
        for d in range(1, m):
            if gcd(d, m) != 1:
                continue
            lam = min(j.bit_count() + ((-j*d) % m).bit_count()
                      for j in range(1, m))
            if lam != n//2 + 1:
                continue
            row = [0] * (m+1)
            for i, x in enumerate(ex):
                row[x] = ex[(i*d) % m]
            if len({row[x] ^ row[x+1] for x in range(0, m, 2)}) < (m+1)//2:
                bad.append(d)
        if n < 9:
            assert not bad
        else:
            assert len(bad) == 63 and min(bad) == 11 and 172 in bad
            assert (-11*17) % m == 324
    print("Smallest odd-dimension unit counterexample verified at n = 9, d = 11")


def envelope(n, lam, bits, counts):
    """Exact convex relaxation of the second and fourth moments.

    A signed residue class r mod P permits the squares (r+iP)^2.  We
    exhibit a rational primal solution and its matching integer dual.
    """
    q = 1 << n
    B = 1 << (n//2-lam)
    P = 1 << bits
    assert P in (2*B, 4*B)
    classes = Counter()
    for r, num in counts.items():
        classes[min(r % P, (-r) % P)] += num
    classes[0] -= 1  # W(0)=0 is fixed
    assert min(classes.values()) >= 0 and sum(classes.values()) == q-1
    squares = {r: sorted({(r+i*P)**2 for i in range(-2, 3)}) for r in classes}
    assert max(max(v) for v in squares.values()) <= (q >> lam)**2
    target2 = 2*q*B**2
    target4 = 8*q*B**4
    initial2 = sum(c*r*r for r, c in classes.items())
    value4 = sum(c*r**4 for r, c in classes.items())
    left = target2 - initial2
    assert left > 0
    moves = []
    for r, c in classes.items():
        v = squares[r]
        for x, y in zip(v, v[1:]):
            moves.append((x+y, (y-x)*c))
    for slope, cap in sorted(moves):
        gain = min(left, cap)
        value4 += slope*gain
        left -= gain
        if not left:
            break
    assert left == 0 and max(r*r for r in classes) <= slope <= 10*B**2

    def dual(a):
        return (a*target2 - target4 +
                sum(c*min(y*(y-a) for y in squares[r]) for r, c in classes.items()))

    gap = value4 - target4
    assert gap == dual(slope)
    if P == 2*B:
        assert gap < 0
        # Interpolating towards r+2P also gives a feasible *larger* fourth
        # moment at the target second moment, proving feasibility at equality.
        assert initial2 <= q*B**2 and (q-1)*(2*P)**2 > target2
        assert (target2-initial2)*(2*P)**2 > target4
    else:
        assert gap > dual(10*B**2) > 0
    return slope, gap, dual(10*B**2)


CASES = [(17, 10959, 6), (17, 13035, 5), (19, 44445, 7), (19, 44885, 6)]


def layer_records():
    rows, bins = [], []
    for n in (17, 19):
        f, ex = primitive(n)
        reps = orbits(n)
        for dim, d, lam in CASES:
            if n != dim:
                continue
            assert gcd(d, (1 << n)-1) == 1
            b = n//2 - lam + 2
            t = traces(f, n, b)
            g = gauss(n, b)
            vals, counts, terms = phase(n, d, lam, b, t, reps, g)
            fwht(n, d, ex, lam, b, vals, reps)
            coarse, low, _ = envelope(n, lam, b-1, counts)
            slope, gap, fixed = envelope(n, lam, b, counts)
            rows.append((n, d, f, lam, b, terms, coarse, low, slope, gap, fixed))
            bins.extend((n, d, r, counts[r]) for r in range(1 << b))
    return rows, bins

def signed_weight(n, x):
    best = n
    for start in range(-2, 3):
        prev = {start: 0}
        for i in range(n):
            now = {}
            for c, cost in prev.items():
                for v in (-1, 0, 1):
                    t = c + v - (x >> i & 1)
                    if t % 2 == 0:
                        a = t // 2
                        now[a] = min(now.get(a, n+1), cost + abs(v))
            prev = now
        best = min(best, prev.get(start, n))
    return best


def height(n, ell):
    # Largest h with (2h)^(4 ell) <= 2^n.
    lo, hi = 0, 1 << (n // (4*ell) + 1)
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if (2*mid)**(4*ell) <= 1 << n:
            lo = mid
        else:
            hi = mid
    return lo


def expressions(n, ell):
    m = (1 << n) - 1
    r = pow(2, pow(ell, -1, n), m)

    def terms(i, h):
        if i == 0:
            yield 0
        else:
            for a in range(-h, h+1):
                for y in terms(i-1, h-abs(a)):
                    yield (a + r*y) % m
    return {x for x in terms(ell, height(n, ell)) if gcd(x, m) == 1}


def small_ratio(n, d, values):
    m = (1 << n) - 1
    for y in values:
        x = d * y % m
        for _ in range(n):
            if x in values:
                return True
            x = x*2 % m
    return False


def short_signed_ratio(n, d):
    m = (1 << n) - 1
    # One positive numerator digit is normalized to position zero.
    vals = [1 << i for i in range(1, n)] + [(d << i) % m for i in range(n)]
    prefixes = {0: -1}

    def put(v, i):
        x = v % m
        if x not in prefixes:
            prefixes[x] = i

    for i, x in enumerate(vals):
        put(x, i)
        put(-x, i)
        for y in vals[:i]:
            for z in (x+y, x-y, y-x, -x-y):
                put(z, i)
    if (-1) % m in prefixes:
        return True
    for r in (1, 2, 3):
        for idx in combinations(range(len(vals)), r):
            s = [1]
            for i in idx:
                x = vals[i]
                s = [a + x for a in s] + [a - x for a in s]
            if any(prefixes.get((-z) % m, n*2) < idx[0] for z in s):
                return True
    return False


def lift_records():
    rows = []
    for n0, d0, _ in CASES:
        n = 3*n0
        m = (1 << n) - 1
        h = (1 << n0) - 1
        a = 0
        for _ in range(10000):
            a = (a + 0x9E3779B97F4A7C15) % (m // h)
            d = h*a + d0
            if d % 7 not in (3, 5, 6) or gcd(d, m) > 1:
                continue
            inv = pow(d, -1, m)
            w, u = d.bit_count(), inv.bit_count()
            r = (d ^ (2*d % m)).bit_count() // 2
            s = (inv ^ (2*inv % m)).bit_count() // 2
            if min(w, u) < n//2-2 or min(r, s) < 12:
                continue
            x, y = signed_weight(n, d), signed_weight(n, inv)
            if min(x, y) < 17:
                continue
            assert d % h == d0 and w >= 25 and u >= 25
            for ell in range(1, n//4+1):
                if gcd(ell, n) == 1:
                    assert not small_ratio(n, d, expressions(n, ell))
            assert not short_signed_ratio(n, d)
            rows.append((n0, d0, n, d, inv, w, u, x, y, r, s))
            break
        else:
            raise AssertionError("No lift in range")
    return rows


def compare(file, header, rows, write):
    if write:
        with (HERE / file).open("w", encoding="ascii", newline="") as f:
            w = csv.writer(f, lineterminator="\n")
            w.writerow(header.split())
            w.writerows(rows)
    assert list(records(file, header)) == rows


def main():
    if sys.argv[1:] not in ([], ["--regenerate-layers"]):
        raise SystemExit("usage: python3 -B verify.py [--regenerate-layers]")
    write = len(sys.argv) == 2
    check_masks()
    check_profiles()
    import minimum
    minimum.verify()
    first_counterexample()
    rows, bins = layer_records()
    compare("layers.csv", "n d f lambda bits terms coarse_slope coarse_gap slope gap fixed_gap",
            rows, write)
    compare("histograms.csv", "n d residue count", bins, write)
    print("Four Jacobi calculations and full Walsh transforms agree, 96 residue bins")
    compare("lifts.csv", "base_n base_d n d inverse wt_d wt_inv signed_d signed_inv runs_d runs_inv",
            lift_records(), write)
    assert 12**12 < 32*11**11
    print("Four subfield exclusions and signed ratio and template checks verified")


if __name__ == "__main__":
    main()
