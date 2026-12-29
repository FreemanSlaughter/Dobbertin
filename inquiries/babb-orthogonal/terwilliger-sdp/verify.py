"""Independent integer and rational certificates. Requires Python 3.10+."""
from argparse import ArgumentParser
from array import array
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
import csv
from fractions import Fraction
from functools import lru_cache
from itertools import combinations
from math import comb, gcd, isqrt
import multiprocessing
import os
from pathlib import Path

HERE = Path(__file__).resolve().parent
DEGREES = (17, 19, 23, 29, 31)
EXTENSION = 37


def low(x, n):
    M = (1 << n) - 1
    return min((x << t) % M for t in range(n))


def seed_prefixes(b):
    """All surviving b-bit prefixes, with length of the repeated word."""
    def visit(v, length, p):
        if length == b:
            yield v, p
            return
        bit = (v >> (p - 1)) & 1
        yield from visit(2*v + bit, length + 1, p)
        if not bit:
            yield from visit(2*v + 1, length + 1, length + 1)
    yield from visit(0, 1, 1)


def extend(v, p, length, n):
    """Continue by the current periodic word up to length n."""
    v <<= n - length
    while p < n:
        v |= v >> p
        p *= 2
    return v


@lru_cache(maxsize=None)
def masks(n, cutoff):
    """One representative for each orbit, by direct subset generation."""
    assert 1 <= cutoff < n
    M = (1 << n) - 1
    buckets = []
    for r in range(1, cutoff+1):
        # The wrap gap must be maximal in a least rotation.
        top = n - ((n+r-1)//r)
        a = array("Q")
        for bits in combinations(range(top, 0, -1), r-1):
            x = 1
            for i in bits:
                x |= 1 << i
            # An even candidate rotation has a still smaller right rotation.
            if all((x << (n-i)) % M >= x for i in bits):
                a.append(x)
        assert len(a) * n == comb(n, r)
        buckets.append(a)
    return buckets


@lru_cache(maxsize=None)
def first_tests(n):
    return [(j, n//2+1+r) for r, B in enumerate(masks(n, 4), 1) for j in B]


def block(args):
    """Iterative lexicographic successor inside one prefix interval."""
    n, b, prefix, p = args
    stop = (prefix + 1) << (n-b)
    M = (1 << n) - 1
    d = extend(prefix, p, b, n)
    tests = first_tests(n)
    passed = []
    total = 0
    while d < stop:
        # The current word has period < n. A last-bit switch gives period n.
        if (d & 1) == 0:
            d += 1
            total += 1
            tie = False
            for j, threshold in tests:
                w = ((j*d) % M).bit_count()
                if w >= threshold:
                    if w > threshold or tie:
                        break
                    tie = True
            else:
                passed.append(d)
        # Switch the last zero to one, then repeat the prefix ending there.
        d += 1
        p = n + 1 - (d & -d).bit_length()
        if p <= b:
            break
        while p < n:
            d |= d >> p
            p *= 2
    return total, passed


def short_side(params):
    """Negative means too cheap or multiple, zero means none, else one j."""
    n, d = params
    k = n//2
    M = (1 << n) - 1
    hit = 0
    for r, B in enumerate(masks(n, k//2), 1):
        threshold = k+1+r
        for j in B:
            w = (j*d % M).bit_count()
            if w >= threshold:
                if w > threshold or hit:
                    return -1
                hit = j
    return hit


def compute(n, jobs):
    assert n >= 17 and all(n % p for p in range(2, isqrt(n)+1))
    M = (1 << n) - 1
    b = 10
    tasks = [(n, b, v, p) for v, p in seed_prefixes(b)]
    total = 0
    passed = set()
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for count, survivors in pool.map(block, tasks):
            total += count
            assert not passed.intersection(survivors)
            passed.update(survivors)
    assert total*n == M-1
    assert all(d == low(d, n) and 0 < d < M for d in passed)
    # An explicit cross-check against all integers at the first degree.
    if n == 17:
        direct = set()
        for d in range(1, M):
            if d != low(d, n):
                continue
            gaps = [threshold - ((d*j) % M).bit_count()
                    for j, threshold in first_tests(n)]
            if min(gaps) >= 0 and gaps.count(0) <= 1:
                direct.add(d)
        assert direct == passed
    inv = {d: low(pow(d, -1, M), n) for d in passed if gcd(d, M) == 1}
    C = sorted(d for d in inv if inv[d] in passed)
    assert all(inv[inv[d]] == d for d in C)
    short_count = sum(map(len, masks(n, n//4)))
    pairs = [(n, d) for d in C]
    # Share large read-only arrays on fork systems. Serial fallback on spawn.
    if "fork" in multiprocessing.get_all_start_methods() and jobs > 1:
        context = multiprocessing.get_context("fork")
        with ProcessPoolExecutor(max_workers=jobs, mp_context=context) as pool:
            hits = dict(zip(C, pool.map(short_side, pairs)))
    else:
        hits = dict(zip(C, map(short_side, pairs)))
    high, nonunit, singles = 0, 0, []
    for d in C:
        v = inv[d]
        if d > v:
            continue
        a, b = hits[d], hits[v]
        if min(a, b) < 0:
            continue
        J = {a, low((-v*b) % M, n)} - {0}
        if not J:
            high += 1 + (d != v)
        elif len(J) == 1:
            j, = J
            assert j.bit_count() + ((-d*j) % M).bit_count() == n//2
            if gcd(j, M) > 1:
                nonunit += 1
            else:
                singles.append((d, j))
    assert singles == ([(41, 8741)] if n == 17 else [])
    return (n, total, len(passed), len(C), short_count, high, nonunit,
            len(singles), *(singles[0] if singles else (0, 0)))


def sign(t):
    return -1 if t % 2 else 1


def formal(n):
    """The signed counts of the Slaughter construction, re-evaluated."""
    q = 1 << n
    s = 1 << (n//2)
    T, = [z for z in (n-2, 2-n) if s*z % n == 2]
    h = q//2
    A = (T*T-1)*(T*T-3)//3
    N3 = (h-A)//16
    N2 = h - (h+8*N3+T*T-1)//4
    N1 = h-1-N3
    D3 = n*(N3 % 2)
    D1 = (T**3-4*T)//3 + 5*D3
    D2 = s - (T**3-T)//6 - 4*D3
    hist = {0: h-N2, T: 1}
    for i, (N, D) in enumerate(((N1, D1), (N2, D2), (N3, D3)), 1):
        assert (N-D) % 2 == 0
        hist[i], hist[-i] = (N+D)//2, (N-D)//2
    assert all(x >= 0 and x % n == (i in {0, T}) for i, x in hist.items())
    assert [sum(x*i**r for i, x in hist.items()) for r in range(5)] == [
        q, 2*s, 2*q, 8*s, 8*q]
    assert sum(x for i, x in hist.items() if i % 2) == h
    A = sum(sign(i)*i*x for i, x in hist.items())
    assert A == 2*s - 2*(T*(T*T-1)//3 + 8*D3)
    return hist, A


def trace_filter(n):
    hist, A = formal(n)
    k = n//2
    v = (A & -A).bit_length()-1
    assert 5 <= v <= k
    # Assignment-independent linear dual for e a power of two.
    L = -(2 << k)
    scale = Fraction(1, A-L)
    dual = {t: -sign(t)*t*scale for t in hist}
    assert all(dual[t]+sign(t)*t*scale == 0 for t in hist)
    assert sum(hist[t]*dual[t] for t in hist)+scale*L == -1
    r = (k+v-1)//(v-1)
    T, = (x for x in hist if abs(x) > 3)
    c = sum(comb(n, i) for i in range(r, k-r+1))
    return n, T, A, v, r, k-r, c


def field(n, polynomial):
    q = 1 << n
    M = q-1
    assert polynomial.bit_length() == n+1
    x, ex = 1, []
    for _ in range(M):
        ex.append(x)
        x <<= 1
        if x >= q:
            x ^= polynomial
    assert x == 1 and set(ex) == set(range(1, q))
    # The complete cycle proves every nonzero residue is a unit.
    trace = [0]*q
    for i, x in enumerate(ex):
        t = 0
        for j in range(n):
            t ^= ex[(i << j) % M]
        assert t in (0, 1)
        trace[x] = t
    return ex, trace


def walsh(n, d, ex, trace):
    q = 1 << n
    M = q-1
    s = 1 << (n//2)
    w = [1]*q
    for i, x in enumerate(ex):
        w[x] = sign(trace[ex[(i*d) % M]])
    h = 1
    while h < q:
        for i in range(0, q, 2*h):
            for j in range(i, i+h):
                w[j], w[j+h] = w[j]+w[j+h], w[j]-w[j+h]
        h *= 2
    assert w[0] == 0 and all(x % s == 0 for x in w)
    # Coefficient of x_j in Tr(alpha^i x) equals Tr(alpha^(i+j)).
    basis = [sum(trace[ex[(i+j) % M]] << j for j in range(n))
             for i in range(M)]
    assert set(basis) == set(ex)
    return [w[y]//s for y in basis]


def verify_trace():
    n, d, j = 17, 41, 8741
    q = 1 << n
    M = q-1
    k = n//2
    e = (-d*j) % M
    assert e == 34832
    m = [i.bit_count()+((-d*i) % M).bit_count() for i in range(1, M)]
    assert min(m) == k
    assert {i for i, w in enumerate(m, 1) if w == k} == {
        (j << i) % M for i in range(n)}
    v = [h.bit_count()+((-j*h) % M).bit_count()+((-e*h) % M).bit_count()-k
         for h in range(1, M)]
    assert min(n-k, min(v)) == 6
    assert {i for i, w in enumerate(v, 1) if w == 6} == {
        (h << i) % M for i in range(n) for h in (41, 865)}
    ex, trace = field(n, 0b100000000000001001)
    actual = walsh(n, d, ex, trace)
    assert actual[0] == -15
    assert all(t % 2 == trace[ex[(e*i) % M]] for i, t in enumerate(actual))
    L = sum(t*sign(trace[ex[(e*i) % M]]) for i, t in enumerate(actual))
    hist, A = formal(n)
    assert (L, A) == (1664, 2752)
    assert L % 128 == 0 and A % 128 == 64
    assert sum(t*t for t in actual) == 2*q

    # Linear equalities for column counts and the signed trace.
    with (HERE / "dual.csv").open(newline="") as f:
        data = list(csv.reader(f))
    assert data[0] == ["constraint", "rhs", "multiplier"]
    assert [row[0] for row in data[1:]] == [*map(str, sorted(hist)), "trace"]
    dual = {key: (int(rhs), Fraction(num)) for key, rhs, num in data[1:]}
    assert {int(k): z for k, (z, x) in dual.items() if k != "trace"} == hist
    assert dual["trace"] == (L, Fraction(1, A-L))
    assert all(dual[str(t)][1]+sign(t)*t*dual["trace"][1] == 0 for t in hist)
    assert sum(rhs*c for rhs, c in dual.values()) == -1
    # An independent rank-one rational dual for the three-vector Gram matrix.
    G = ((2*q, 2*q, A), (2*q, 2*q, L), (A, L, q))
    z = (1, -1, Fraction(L-A, q))
    value = sum(z[i]*G[i][j]*z[j] for i in range(3) for j in range(3))
    assert value == -Fraction(289, 32)

    # The divisibility condition without APN does not imply almost bent.
    assert min(i.bit_count()+((-11*i) % M).bit_count()
               for i in range(1, M)) == 9
    eleven = Counter(walsh(n, 11, ex, trace))
    eleven[0] += 1
    assert eleven == {-4: 1377, -2: 27132, 0: 73798, 2: 27388, 4: 1377}
    print("n=17 signed trace, zero-sum layers, rational duals and d=11 verified")


def check_psd(B):
    """Exact elimination, including zero pivots."""
    m = len(B)
    assert all(B[i][j] == B[j][i] for i in range(m) for j in range(i))
    for i in range(m):
        p = B[i][i]
        assert p >= 0
        if not p:
            assert not any(B[i][i:])
            continue
        for j in range(i+1, m):
            c = B[i][j] / p
            assert isinstance(c, Fraction)
            if c:
                for k in range(j, m):
                    B[j][k] -= c*B[i][k]


def check_gold():
    n, d = 5, 3
    q = 1 << n
    M = q-1
    s = 1 << (n//2)
    ex, trace = field(n, 0b100101)
    t = walsh(n, d, ex, trace)
    lg = {x: i for i, x in enumerate(ex)}

    def power(x):
        return ex[lg[x]*d % M] if x else 0

    for i in range(M):
        assert sum(t[k]*t[(i+k) % M] for k in range(M)) == 2*q*(i == 0)
        for j in range(M):
            count = sum(power(ex[(i+k) % M] ^ ex[j]) ^ power(x) == 1
                        for k, x in enumerate(ex))
            # y = 0, z = 1 and the projective point at infinity
            count += (j == 0) + (i == 0)
            triple = sum(t[k]*t[(i+k) % M]*t[(j+k) % M] for k in range(M))
            assert triple == 4*s*(count-1)
            if i == 0:
                assert triple in (0, 8*s)

    # Saturation at each normalized triple and at no other nonzero pair.
    w = [0]*q
    for i, x in enumerate(ex):
        w[x] = s*t[i]
    relabel = [[0]+[ex[(lg[a]+i) % M] for a in range(1, q)] for i in range(M)]
    for c in range(q):
        assert sum(w[a]*w[a ^ c] for a in range(q)) == (c == 0)*q*q
    for i in range(M):
        for j in range(M):
            total = sum(w[a]*w[b]*w[relabel[i][a] ^ relabel[j][b]]
                        for a in range(q) for b in range(q))
            assert total == q**3*(power(ex[i]) ^ power(ex[j]) == 1)
    # All normalized parameters split into six relabelings and n shifts.
    params = set(range(2, q))
    while params:
        x = min(params)
        y = ex[-lg[x] % M]
        z = ex[-lg[x ^ 1] % M]
        orbit = {ex[(lg[u] << j) % M] for j in range(n)
                 for u in (x, x ^ 1, y, y ^ 1, z, z ^ 1)}
        assert len(orbit) == 6*n and orbit <= params
        params -= orbit

    # Binary linear trace code. Zero is a separate coefficient option.
    rows = []
    for slope in (1, d):
        rows.append([0]+[sum(trace[ex[(i+slope*j) % M]] << j for j in range(M))
                          for i in range(M)])
    C = {x ^ y for x in rows[0] for y in rows[1]}
    assert len(C) == q*q
    A = Counter(x.bit_count() for x in C)
    # Number of ordered pairs at distance k is |C| A[k].
    inside = Counter((x.bit_count(), y.bit_count(), (x ^ y).bit_count())
                     for x in C for y in C)
    outside = Counter()
    for k, num in A.items():
        for u in range(k+1):
            for h in range(M-k+1):
                i, j = h+u, h+k-u
                outside[i, j, k] = num*comb(k, u)*comb(M-k, h) - inside[i, j, k]
    assert set(inside) <= set(outside)
    assert min(outside.values()) >= 0
    assert sum(outside.values()) == ((1 << M)-len(C))*len(C)
    for r in range(M//2+1):
        coeff = [Fraction(1) for _ in range(r+1)]
        for j in range(r-1, -1, -1):
            coeff[j] = -coeff[j+1]*Fraction(r-j, M-r+1-j)
        # Small reduction first. Terms vanish outside r <= i,j <= M-r.
        # Retain all i,j >= r in the check, without using the upper cutoff.
        matrices = [[[Fraction(0) for _ in range(M+1)] for _ in range(M+1)]
                    for _ in range(2)]
        for i, j, k in outside:
            if min(i, j) < r:
                continue
            h = (i+j-k)//2
            assert 2*h == i+j-k
            g = sum(coeff[u]*comb(h, u)*comb(i-u, r-u)*comb(j-u, r-u)
                    for u in range(min(h, r)+1))
            matrices[0][i][j] += g*inside[i, j, k]
            matrices[1][i][j] += g*outside[i, j, k]
        for B in matrices:
            check_psd(B)
    print("Gold n=5 verified, 63 autocorrelations, 1,922 triples and 32 rational PSD blocks")


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = ArgumentParser()
    parser.add_argument("--jobs", type=int, default=min(6, os.cpu_count() or 1))
    parser.add_argument("--extended", action="store_true", help="also enumerate n=37")
    args = parser.parse_args()
    if args.jobs < 1:
        parser.error("a positive worker count is required")
    with (HERE / "classes.csv").open(newline="") as f:
        rows = list(csv.reader(f))
    assert rows[0] == ["n", "necklaces", "pass4", "inverse_closed", "short_masks",
                       "high", "single_nonunit", "single_unit", "d", "j"]
    assert [int(r[0]) for r in rows[1:]] == [*DEGREES, EXTENSION]
    primes = [n for n in range(17, 252) if all(n % p for p in range(2, isqrt(n)+1))]
    with (HERE / "trace.csv").open(newline="") as f:
        trace_rows = list(csv.reader(f))
    assert trace_rows[0] == ["n", "T", "A", "v", "min_weight", "max_weight",
                            "words_in_interval"]
    assert [tuple(map(int, row)) for row in trace_rows[1:]] == [
        trace_filter(n) for n in primes]
    print(f"Formal histogram and signed trace checked in {len(primes)} prime degrees")
    verify_trace()
    check_gold()
    for row in rows[1:]:
        n = int(row[0])
        if n == EXTENSION and not args.extended:
            print("Additional n=37 census available via --extended")
            continue
        expected = tuple(map(int, row))
        result = compute(n, args.jobs)
        assert result == expected, (result, expected)
        print(f"n={n} verified over {result[1]:,} rotation classes", flush=True)
    print("All selected checks passed")


if __name__ == "__main__":
    main()
