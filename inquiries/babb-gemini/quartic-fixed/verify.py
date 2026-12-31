#!/usr/bin/env python3
"""Independent exact arithmetic and finite-field tests for fixed.tex."""
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import comb, gcd, isqrt
from heapq import heappop, heappush

if not __debug__:
    raise RuntimeError("Run without -O")


K = 1328
J = 442


def bounds():
    units = [tuple(int(i == j) for i in range(4)) for j in range(4)]
    diff = {tuple(x - y for x, y in zip(a, b)) for a in units for b in units}
    three = {tuple(map(sum, zip(*t))) for t in product(diff, repeat=3)}
    counts = Counter(sum(x for x in t if x > 0) for t in three)
    assert counts == {0: 1, 1: 12, 2: 42, 3: 92}
    for k in (1, 2, 3):
        assert counts[k] == sum(comb(4, r) * comb(4-r, s) *
                                comb(k-1, r-1) * comb(k-1, s-1)
                                for r in range(1, 4) for s in range(1, 5-r))
    assert J == 3 * len(three) + 1 and K - 4 == 3 * J - 2
    assert K**3 == 2342039552 and K**2 == 1763584
    assert 8**3 < K**3 and 8**2 == 64 and 8 < 64 and K > 3 * J
    # All remainders when the last block leaves an unused arc.
    assert max(J + rem + J - 1 for rem in range(J)) == K - 4
    assert min(J + rem - (J - 1) for rem in range(J)) == 1
    return len(three)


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


def escape(e=67):
    """All triples with first step 1. Organize candidate exit paths by endpoint."""
    count = 0
    for a, b in combinations(range(2, e), 2):
        steps = (1, a, b)
        R = {0} | {-s % e for s in steps}
        walks = {}

        def visit(x, path, seen):
            if x not in R:
                walks.setdefault(x, []).append(path)
                return
            for step in steps:
                y = (x + step) % e
                if y not in seen:
                    visit(y, path + (step,), seen | {y})

        def first_exit(path):
            x = 0
            for i, s in enumerate(path, 1):
                x = (x+s) % e
                if x not in R:
                    return i
            raise AssertionError(path)

        visit(0, (), {0})
        for paths in walks.values():
            for P, T in permutations(paths, 2):
                if len(P) > len(T):
                    continue
                assert max(len(P), len(T)) <= 4
                if any((s+t) % e == 0 for path in (P, T)
                       for s, t in combinations(path, 2)):
                    continue
                if any(first_exit(perm) < len(P) for path in (P, T)
                       for perm in permutations(path)):
                    continue
                if all(P.count(s) <= T.count(s) for s in steps):
                    continue
                # Any remaining tie would identify the costs in a small ratio.
                assert len(P) == 1 and len(set(T)) == 1 and 2 <= len(T) <= 4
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
    if removed is not None and horizontal:
        heights, contact = segment(e, U, Z, R, removed, *horizontal)
    elif removed is not None:
        assert removed not in R and U[1] == 1
        h = min((r-removed) % e for r in R)
        assert h + 4 < min(e, U[2])
        heights = [max(0, h+4 - ((x-removed) % e)) for x in range(e)]
        contact = (removed+h) % e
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


def stronger_bounds():
    H, N, lower = 1 << 52, 1 << 41, 1 << 108
    assert K**2 < N*K < H and N*K**2 < lower
    assert lower > K*(1 << 97)
    assert (1 << 40)+K <= N
    assert lower//2-2-H >= H**2 + H
    assert lower//2+2+3*H < lower
    T0, M = 1 << 24, 1 << 32
    assert 55*T0 + 7*K < M
    assert 55*(4*M)+8*M < 1 << 97
    assert M+K+K**2 <= 4*M-K
    for T in (T0, 4*M):
        blocks = 3*(6*T+150)+1
        assert 3*blocks - 2 < 55*T and 3*blocks < 1 << 97
        assert T-K >= 2*K**2
        assert 55*T+4*K < 1 << 40
    count = 0
    for j in range(2, 51):
        for h in range(1, j):
            if gcd(h, j) != 1:
                continue
            # Negative displacement. At the terminal site the pivot
            # determinant must be odd even for overlapping slots.
            for ell in {1, h, j, j-h, 2*h, 2*j, j+h, 2*j+1}:
                powers = [{h,j},{-h,j-h},{-j,h-j},{ell,ell+h,ell+j}]
                cols = (-j,-h,h,ell+j)
                assert len(set(cols)) == 4
                terms = sum(all(x in row for x,row in zip(p,powers))
                            for p in permutations(cols))
                assert terms % 2
                count += 1
    return count


def intersections():
    count = 0
    for e in (257, 503):
        for a, b in ((12, 51), (-1, 17), (-1, 2), (11, -11)):
            U = (0, 1, e+a % e, 3*e+b % e)
            assert gcd(e, *U) == 1
            D = {(u-v) % e for u in U for v in U}
            E = {(x+y+z) % e for x, y, z in product(D, repeat=3)}
            for x in (0, e-5):
                w = next(y % e for y in range(x+27, x+e) if (y-x) % e not in E)
                z = next(y for y in range(e) if all((y-r) % e not in E for r in (x,w)))
                for removed in (None, x, w, z):
                    check_matrix(e, U, {x,w,z}, removed)
                    count += 1
    return count


def transfer_tests():
    tests, deficient = 0, 0
    for e,d in ((503,1),(502,1),(502,2)):
        for h,j in ((1,2),(2,5),(3,4)):
            displacements = [-1,-h,-j,-(j-h),-13,1,3,7,13]
            for a in (1,2):
                for P in sorted(set(displacements)):
                    if P in (a*h,a*j):
                        continue
                    if (P*d+3*e) % a:
                        continue
                    b = (P*d+3*e)//a
                    if gcd(e,d,b) != 1:
                        continue
                    U = (0,h*d,j*d,b)
                    assert all(e//gcd(e,u-v) > 64 for u,v in combinations(U,2))
                    for v,gap in ((0,0),(e-4,b)):
                        x = (v+65*d+gap)%e
                        assert x != v
                        act = {v,x}
                        deficient += check_matrix(e,U,act,None)
                        check_matrix(e,U,act,v,(d,(h,j)))
                        tests += 1
    # Off-axis active sites. Here 3*b is almost zero modulo e for the first b.
    e,d = 503,1
    for b in (2*e+167,2*e+138):
        for steps in ((1,2),(2,5)):
            U = (0,*steps,b)
            for gap,t in product((0,b),(-b,2*b)):
                act = {0,(80+gap)%e,(t+41)%e}
                check_matrix(e,U,act,0,(d,steps))
                tests += 1
    for steps in ((1,2,4),(2,3,5),(2,4,7)):
        for d in (1,11,509):
            U = (0,*(d*j for j in steps))
            check_matrix(503,U,{0,251*d%503},0,(d,steps))
            tests += 1
    assert deficient > 0
    return tests, deficient


if __name__ == "__main__":
    print("Formal differences", bounds())
    print("Betti calculations", betti())
    print("Local exit graphs", escape())
    print("Full and retained Jacobian pairs", intersections())
    print("Terminal exponent minors", stronger_bounds())
    print("Transfers and observed deficient blocks", transfer_tests())
