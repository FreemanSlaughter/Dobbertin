#!/usr/bin/env python3
"""Verify the torus bound by an independent walk with unbounded integers."""

import csv
from math import gcd
from pathlib import Path
from random import Random

if not __debug__:
    raise SystemExit("Please run Python without -O.")

ROOT = Path(__file__).resolve().parent


def setup(n, s, seed):
    """Construct the first dictionary by fraction-free elimination."""
    k, h = 3*n, 8*n

    def weight(i, j):
        r = (j-i) % n
        return (1 << ((i+r)*s//n - i*s//n)) if r < 4 else 0

    def entry(j, col):
        i, a = divmod(j, 3)
        t, b = divmod(col, 4)
        delta = int(a == b) - int(b == 3)
        return -delta*weight(i, t) if t < n else delta*int(i == t-n)

    basis = [4*i for i in range(n)]
    basis += [4*i+v for i in range(n, 2*n) for v in (1, 2)]
    eq = [[entry(j, x) for x in range(h)] for j in range(k)]
    d = 1
    for i, col in enumerate(basis):
        j = next(j for j in range(i, k) if eq[j][col])
        eq[j], eq[i] = eq[i], eq[j]
        pivot = eq[i]
        for j, row in enumerate(eq):
            if i != j:
                eq[j] = [(pivot[col]*x-row[col]*y)//d
                         for x, y in zip(row, pivot)]
        d = pivot[col]
    if d < 0:
        eq = [[-x for x in row] for row in eq]
        d = -d
    g = gcd(n, 4)
    assert d * ((1 << s)-1) == ((1 << (4*s//g))-1)**g
    for i, row in enumerate(eq):
        assert all(row[b] == (d if i == j else 0)
                   for j, b in enumerate(basis))
    rng = Random(seed)
    rhs = [d * rng.randrange(1, 1 << 34) for _ in basis]
    rows = [sum(x << (64*j) for j, x in enumerate(row)) for row in eq]
    return basis, rows, d, rhs


def walk(n, s, seed):
    """Traverse only mixed edges and retain residual directions per basis."""
    basis, rows, d, rhs = setup(n, s, seed)
    mask = sum(1 << x for x in basis)
    full = (1 << (8*n))-1
    m1, m3, m5 = full//15, full//5, full//3
    low = m1 & ((1 << (4*n))-1)
    high = 2*low
    # Rows are signed integers evaluated in radix 2^64. Add 2^63
    # to every digit before extracting a single coefficient.
    sign, radix_mask = 1 << 63, (1 << 64)-1
    bias = sign*((1 << (512*n))-1)//radix_mask
    stack = bytearray()
    seen = {}
    factor = [[2**i * 3**(n-i-j) if i+j <= n else 0
               for j in range(n+1)] for i in range(n+1)]
    total = uncut = 0
    descend = True
    while True:
        if descend:
            # Add within pairs of bits and then within each four-bit
            # group. Its occupancy 0, 1 or 2 gives dimension 3, 2 or 1.
            z = mask-((mask >> 1) & m5)
            z = (z & m3)+((z >> 2) & m3)
            uncut += d
            total += d * factor[(z & low).bit_count()][(z & high).bit_count()]
            todo = (full ^ mask) & ~(15*((z >> 1) & m1))
            if stack:
                todo &= ~(1 << stack[-1])
            seen[mask] = todo
            if len(seen) % 500000 == 0:
                print(f"{len(seen):,} vertices, partial sum {total:,}", flush=True)
        else:
            todo = seen[mask]
        while todo:
            bit = todo & -todo
            todo ^= bit
            j = bit.bit_length()-1
            shift = 64*j
            col = [(((v + bias) >> shift) & radix_mask)-sign for v in rows]
            i, u, v, tied = -1, 0, 0, False
            for a, c in enumerate(col):
                if c > 0:
                    if i < 0 or rhs[a]*v < u*c:
                        i, u, v, tied = a, rhs[a], c, False
                    elif rhs[a]*v == u*c:
                        tied = True
            if i < 0:
                continue  # unbounded ray
            assert not tied
            out = basis[i]
            new = mask ^ bit ^ (1 << out)
            if new not in seen:
                descend = True
                stack.append(i)
                stack.append(out)
                break
            # A processed edge need not be traversed from its other end.
            if (seen[new] >> out) & 1:
                seen[new] ^= 1 << out
        else:
            if not stack:
                break
            j, i = stack.pop(), stack.pop()
            out = basis[i]
            new = mask ^ (1 << j) ^ (1 << out)
            shift = 64*j
            col = [(((v + bias) >> shift) & radix_mask)-sign for v in rows]
            v = col[i]
            assert v > 0
            descend = False
            todo = 0
        seen[mask] = todo
        pivot = rows[i]
        for a, c in enumerate(col):
            if a == i or (not c and v == d):
                continue
            rows[a] = (v*rows[a] - c*pivot)//d
            rhs[a] = (v*rhs[a] - c*rhs[i])//d
            assert rhs[a] > 0
        d, basis[i], mask = v, j, new
    return len(seen), total, uncut


def check():
    with (ROOT / "cases.csv").open(newline="", encoding="ascii") as f:
        header, values = list(csv.reader(f))
    assert header == ["n", "t", "ell", "s", "bound", "uncut"]
    n, t, ell, s, bound, uncut = map(int, values)
    assert (n, t, ell, s) == (89, 12, 7, 5)
    assert gcd(n, ell) == gcd(s, ell) == 1 and (ell*t+s) % n == 0
    assert len({i*t % n for i in range(4)}) == 4
    # At most 15 columns from the first 7 groups of four, of which
    # at most 7 have color 3. Column norms are at most 16, 10, sqrt(3).
    assert 16**7 * 10**8 * 3**3 < 1 << 63
    count, observed, raw = walk(ell, s, 122333)
    assert (observed, raw) == (bound, uncut)
    assert bound**2 < 1 << n
    print(f"PASS ({n},{t}), {count:,} independent cells, B={bound:,}")


if __name__ == "__main__":
    check()
