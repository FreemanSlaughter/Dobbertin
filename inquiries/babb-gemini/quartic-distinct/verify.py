#!/usr/bin/env python3
"""Exact arithmetic and characteristic-two checks for distinct.tex."""
from fractions import Fraction as Q
from math import comb, gcd, isqrt
from itertools import combinations, permutations, product
from heapq import heappop, heappush

if not __debug__:
    raise RuntimeError("Run without -O")


def homogeneous(d, p, q):
    """Newton sums of the extended degree list, without a power series package."""
    H = [1]
    S = [0] + [2*p*2**i + 2*q*3**i for i in range(1, d+1)]
    for j in range(1, d+1):
        value, rem = divmod(sum(S[i] * H[j-i] for i in range(1, j+1)), j)
        assert not rem
        H.append(value)
    return H


def betti():
    z = Q(1, 6)
    assert 9 / z / (1-2*z)**2 == Q(243, 2) < 2**7
    assert 4 / (1-z)**2 == Q(144, 25) < 2**3
    count = 0
    for e in range(1, 25):
        for s in range(1, 3*e+1):
            H = homogeneous(e, s, e)
            d = 2 * (s + e)
            volume = 4**s * 9**e
            raw = sum(volume * sum((-1)**i * comb(d+j, i) * H[j-i]
                                   for i in range(j+1)) - (j > 0) * (-1)**j
                      for j in range(e+1))
            shifted = sum(comb(2*s+i-1, i) * comb(2*e+j-i-1, j-i) * 2**(j-i)
                          for j in range(e, -1, -2) for i in range(j+1))
            assert raw == e % 2 + volume * shifted
            assert raw - 1 < Q(243, 2)**e * Q(144, 25)**s
            count += 1
    return count


# Arithmetic in F_{2^17}. The full nonzero cycle checks the modulus itself.
period = (1 << 17) - 1
assert all(period % i for i in range(2, isqrt(period)+1))
power = []
log = [-1] * (period + 1)
x = 1
for j in range(period):
    assert x and log[x] == -1
    log[x] = j
    power.append(x)
    x <<= 1
    if x > period:
        x ^= (1 << 17) | 9
assert x == 1 and min(log[1:]) >= 0


def mul(x, y):
    return power[(log[x]+log[y]) % period] if x and y else 0


def prod(seq):
    x = 1
    for y in seq:
        x = mul(x, y)
    return x


def frob(x, n):
    return power[(log[x] << (n % 17)) % period] if x else 0


def rank(rows):
    pivots = {}
    for row in rows:
        row = row.copy()
        while row:
            i = min(row)
            if i not in pivots:
                pivots[i] = row
                break
            old = pivots[i]
            factor = power[(log[row[i]] - log[old[i]]) % period]
            for j, value in old.items():
                entry = row.get(j, 0) ^ mul(factor, value)
                if entry:
                    row[j] = entry
                else:
                    row.pop(j, None)
    return len(pivots)


def tori(e, U, activated):
    # Solve four equations per site on the exponent group modulo 2^17-1.
    def character(x, u):
        answer = {}
        for t in U:
            if t != u:
                q, y = divmod(x+t-u, e)
                assert y not in answer
                answer[y] = pow(2, q, period)
        return answer

    basis = {}
    for w in sorted(activated):
        for u in U:
            row = character(w, u)
            while row and min(row) in basis:
                i = min(row)
                fact = row[i]
                for j, x in basis[i].items():
                    entry = (row.get(j, 0) - fact * x) % period
                    if entry:
                        row[j] = entry
                    else:
                        row.pop(j, None)
            assert row
            i = min(row)
            inv = pow(row[i], -1, period)
            basis[i] = {j: x * inv % period for j, x in row.items()}

    for attempt in range(1, 65):
        values = [pow(x+2, 3+attempt, period) for x in range(e)]
        for i in sorted(basis, reverse=True):
            values[i] = -sum(x * values[j] for j, x in basis[i].items()
                              if j != i) % period
        if all((sum(values[j] * f for j, f in character(x, u).items()) % period == 0)
               == (x in activated) for x in range(e) for u in U):
            return [power[v] for v in values]
    raise AssertionError((e, U, activated))


def segment(e, U, Z, R, v, d, letters):
    """Shortest costs and an independent evaluation of the path sum."""
    r = min(t for t in range(1, e) if (v + t*d) % e in R)
    assert r >= max(letters)**2
    cap = (r + 4 * max(letters)) * d
    dist = [cap+1] * e
    dist[v] = 0
    queue = [(0, v)]
    while queue:
        cost, x = heappop(queue)
        if cost > dist[x]:
            continue
        for step in U[1:]:
            y = (x+step) % e
            if cost + step < dist[y]:
                dist[y] = cost + step
                heappush(queue, (dist[y], y))
    assert all(dist[(v+t*d) % e] == t*d for t in range(r, cap//d + 1))

    def entry(i):
        q, x = divmod(v+i, e)
        return frob(Z[x], q)

    # Sum paths forwards, independently of the descending recurrence in the paper.
    start = [1] + [0]*r
    for s in range(r):
        center = prod(entry(s*d+u) for u in U if u) ^ 1
        assert bool(center) == bool(s)
        coeff = start[s]
        if s and coeff:
            coeff = power[(log[coeff] - log[center]) % period]
        for i in letters:
            if s+i <= r:
                fwd = prod(entry(s*d+u) for u in U if u != i*d) ^ 1
                start[s+i] ^= mul(coeff, fwd)
    assert start[r], (e, U, v, d, letters, r)
    return [max(0, cap-x) for x in dist], (v+r*d) % e


def check_matrix(e, U, activated, removed, horizontal=None):
    still = activated - {removed}
    Z = tori(e, U, activated)
    W = [power[7*j+1] if j in still else 0 for j in range(e)]
    R = {(w-u) % e for w in still for u in U}
    assert len(R) == 4 * len(still)
    heights = [0] * e
    if removed is not None:
        assert horizontal
        heights, contact = segment(e, U, Z, R, removed, *horizontal)
    old = heights.copy()
    # Independent dynamic program for a first exit within 4 steps.
    for x in R:
        heights[x] = max(old) + 5*max(U)
    for _ in range(4):
        heights = [old[x] if x not in R else
                   min(u + heights[(x+u) % e] for u in U[1:]) for x in range(e)]
    assert all(old[x] <= heights[x] <= u + heights[(x+u) % e]
               for x in range(e) for u in U)
    if removed is not None:
        assert heights[contact] == old[contact]
    shifts = [(x+heights[x]) // e for x in range(e)]
    rows = []
    kept = []
    for x in range(e):
        columns = []
        entries = []
        for u in U:
            q, y = divmod(x+u, e)
            exp = q + shifts[y] - shifts[x]
            assert exp >= 0
            z, w = frob(Z[y], q-shifts[x]), frob(W[y], q-shifts[x])
            entries.append((1, z, w ^ 1, z ^ w))
            if exp == 0:
                columns.append((y, heights[x] == u+heights[y]))
            else:
                columns.append(None)
        total = 0
        for j in range(4):
            total ^= prod(row[j] for row in entries)
        assert total == 0
        full, tight = {}, {}
        for k, col in enumerate(columns):
            if col is None:
                continue
            y, keep = col
            terms = [prod(entries[i][j] for i in range(4) if i != k)
                     for j in range(4)]
            for c, value in ((y, terms[1] ^ terms[3]), (e+y, terms[2] ^ terms[3])):
                if value:
                    full[c] = value
                    if keep:
                        tight[c] = value
        rows.append(full)
        kept.append(tight)
    assert rank(rows) == rank(kept) == e
    return len(R) - rank([{j: x for j, x in kept[i].items() if j < e} for i in R])


def characters(e, U):
    # Integer exponent vectors. Remove a common power of two in each row.
    assert len(set(u % e for u in U)) == 4 and gcd(e,*U) == 1
    basis = {}

    def character(v,j):
        sites = [divmod(v+i-j,e) for i in U if i != j]
        lo = min(q for q,x in sites)
        return {x:1<<(q-lo) for q,x in sites}

    def reduce_row(row):
        while row and min(row) in basis:
            j = min(row)
            p = basis[j]
            a, b = p[j], row[j]
            row = {x: a*row.get(x,0)-b*p.get(x,0) for x in row.keys()|p.keys()
                   if a*row.get(x,0) != b*p.get(x,0)}
        return row

    window = set()
    for j in U:
        row = character(0,j)
        window.update(row)
        row = reduce_row(row)
        assert row
        basis[min(row)] = row
    checks = 0
    for j in U:
        t = next(t for t in U if t != j)
        # A relation requires (v+t-j) to lie in the active window.
        for x in window:
            v = (x+j-t) % e
            if v:
                row = character(v,j)
                if row.keys() <= window:
                    checks += 1
                    assert reduce_row(row), (e,U,v,j)
    return checks


def character_tests():
    count = checks = 0
    for n in range(2, 13):
        period0 = 97
        e = period0 * n
        for length in range(1,4):
            # Two residue classes modulo 97, with 0 and 1 included.
            for left in combinations(range(1,n),length-1):
                for right in combinations(range(1,n),3-length):
                    U = [0,1] + [period0*t for t in left] + [1+period0*t for t in right]
                    for lift in ((0,0,0,0),(0,0,1,3)):
                        checks += characters(e,tuple(x+e*r for x,r in zip(U,lift)))
                        count += 1
        for repeated in (0,1,2):
            for k in range(1,n):
                for end in (2,3,5):
                    U = (0,1,end,(0,1,end)[repeated] + period0*k)
                    checks += characters(e,U)
                    count += 1
    return count, checks


def constants():
    K = 1328
    assert K**3 == 2342039552 and K**2 == 1763584
    assert K**3 > 8**3 and K**3 > 6 * (8**2)**2
    assert K**3 > 2 * (4 * K + 8)
    assert (1 << 34) - K > 4*K + K**2
    assert 2*(1 << 40) + 17*(1 << 32) < 1 << 97
    assert 14*K**3 > 300
    assert 2**108 > K**3


def exit_tests():
    """Independent binary elimination on local normalized Z blocks."""
    cases = deficient = 0
    for e in (30, 36, 48, 60):
        for a,b in combinations((t for t in range(1,e) if t != e//2),2):
            if gcd(e//2,a,b) != 1:
                continue
            for c,d,q in ((a,b,e//2),(a+e,b+e,e//2),(a,b+e,e//2),(b,a+e,3*e//2)):
                steps = (q,c,d)
                R = {0} | {-i % e for i in steps}
                for y in {(x+i) % e for x in R for i in steps} - R:
                    dist = [sum(steps)*e]*e
                    queue = [(0,y)]
                    dist[y] = 0
                    while queue:
                        cost,t = heappop(queue)
                        if cost != dist[t]:
                            continue
                        for u in steps:
                            z = (t-u) % e
                            if cost+u < dist[z]:
                                dist[z] = cost+u
                                heappush(queue,(dist[z],z))
                    pivots = {}
                    for x in R:
                        row = sum(1 << ((x+u)%e) for u in (0,*steps)
                                  if (x+u)%e and dist[x] == u+dist[(x+u)%e])
                        while row and row.bit_length() in pivots:
                            row ^= pivots[row.bit_length()]
                        if row:
                            pivots[row.bit_length()] = row
                    cases += 1
                    if len(pivots) < 4:
                        assert len(pivots) == 3
                        assert (c+d)%e == 0 or q+c == d
                        assert dist[0] == q+dist[q%e]
                        deficient += 1
    assert deficient
    return cases, deficient


def geometry():
    count = missing = 0
    for e in (502, 514):
        q = e//2
        for d in (1, e+1, 2*e+1):
            for b in (d+q, 3*e-1):
                U = (0,d,b,q)
                for v in (0,e-8):
                    for gap in (0,q):
                        w = (v+41*d+gap)%e
                        missing += check_matrix(e,U,{w},None)
                        missing += check_matrix(e,U,{v,w},v,(d,(1,)))
                        count += 2
        for h,j in ((1,2),(1,3),(2,3),(2,5),(3,4)):
            for d in (1,2):
                for t in (0,h,j):
                    b = 3*q+t*d
                    U = (0,h*d,j*d,b)
                    assert gcd(e,*U) == 1
                    for v, gap in product((0,e-2),(0,b)):
                        w = (v+75*d+gap)%e
                        check_matrix(e,U,{v,w},v,(d,(h,j)))
                        count += 1
    assert missing
    return count, missing


if __name__ == "__main__":
    constants()
    print("Betti coefficients and constants", betti())
    print("Templates and nontrivial character checks", character_tests())
    print("Exit matrices and deficiencies", exit_tests())
    print("Full Jacobian checks and deficient Z blocks", geometry())
