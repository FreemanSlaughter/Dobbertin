"""Exact spectra on Mythos's two-term grid, including the regular U3 counts.

Use python3 -B spectra.py to reconstruct and check the included table.
Use --write to regenerate it. Requires Python 3.10+ and the repository.
"""
import argparse
from array import array
from collections import Counter
import csv
from math import gcd
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]/"templates"))
from standard import search, verify

# The polynomial basis uses X^n plus the indicated tail in binary.
TAIL = {3: 3, 4: 3, 5: 5, 6: 3, 7: 3, 8: 29, 9: 17, 10: 9, 11: 5,
        12: 83, 13: 27, 14: 43, 15: 3, 16: 45, 17: 9, 18: 39, 19: 39}
HEADER = ["n", "a", "e", "d", "W", "S2", "max_r", "r_1", "regular", "family", "histogram"]


def tables(n):
    q = 1 << n
    power, log = array("I", [0])*(q-1), array("I", [0])*q
    assert power.itemsize >= 4
    x = 1
    for i in range(q-1):
        assert 0 < x < q and log[x] == 0
        power[i], log[x] = x, i+1
        x <<= 1
        if x & q:
            x ^= q | TAIL[n]
    assert x == 1
    for x in range(1, q):
        log[x] -= 1
    return power, log


def summary(counts, regular):
    hist = Counter(counts)
    q = len(counts)
    assert sum(hist.values()) == q
    assert sum(r*k for r, k in hist.items()) == q//2
    W = sum(k for r, k in hist.items() if r % 2)
    S2 = sum(r*(r-1)*k for r, k in hist.items())
    assert 0 <= regular <= 4*S2 and regular % 4 == 0
    assert (W == q//2) == (S2 == 0) == (max(hist) == 1)
    return W, S2, max(hist), counts[1], regular, " ".join(f"{r}:{hist[r]}" for r in sorted(hist))


def spectrum(power, log, d):
    """Return W, S2, largest r, r_1, regular ordered quadruples, histogram."""
    M = len(power)
    q = M+1
    assert 1 <= d <= M
    counts = array("I", [0])*q
    counts[1] = 1  # the binary input pair
    for x in range(2, q, 2):
        counts[power[log[x]*d % M] ^ power[log[x+1]*d % M]] += 1
    # First remove the binary pair from the r_1 bin.
    counts[1] -= 1
    regular = 4*sum(r*(r-1) for r in counts if r > 1)
    # Then remove first pairs with equal slopes, once per reciprocal pair.
    g = gcd(d-1, M)
    for i in range(1, g//2 + 1):
        index = i*(M//g)
        z = power[index]
        b = power[(index-log[z ^ 1])*(d-1) % M]
        assert counts[b] >= 1
        regular -= 4*(counts[b]-1)
    counts[1] += 1
    return summary(counts, regular)


def direct(n, d):
    """Small-degree independent polynomial arithmetic and ordered quadruple count."""
    q = 1 << n

    def multiply(x, y):
        out = 0
        while y:
            if y & 1:
                out ^= x
            y >>= 1
            x <<= 1
            if x & q:
                x ^= q | TAIL[n]
        return out

    def raised(x):
        a, e = 1, d
        while e:
            if e & 1:
                a = multiply(a, x)
            x, e = multiply(x, x), e//2
        return a

    val = [raised(x) for x in range(q)]
    deriv = [val[x] ^ val[x ^ 1] for x in range(q)]
    counts = [0]*q
    for x in range(0, q, 2):
        counts[deriv[x]] += 1
    regular = 0
    for x in range(2, q):
        if multiply(val[x], x ^ 1) == multiply(val[x ^ 1], x):
            continue
        for y in range(2, q):
            if x ^ y > 1 and deriv[x] == deriv[y]:
                regular += 1
    return summary(counts, regular)


def grid():
    for n in range(3, 20):
        power, log = tables(n)
        M = (1 << n)-1
        cache = {}
        if n <= 8:
            for d in range(1, M+1):
                result = spectrum(power, log, d)
                assert result == direct(n, d), (n, d)
                cache[d] = result
        for a in range(-15, 16, 2):
            for e in range(n):
                d = (a+(1 << e)) % M or M
                if d not in cache:
                    cache[d] = spectrum(power, log, d)
                W, S2, peak, r1, regular, hist = cache[d]
                ans = search(n, d % M)
                assert bool(ans) == (S2 == 0), (n, a, e, d)
                if ans:
                    verify(n, d % M, ans)
                yield [n, a, e, d, W, S2, peak, r1, regular, ans["family"] if ans else "", hist]
        print(f"n={n:2d}  positions={16*n:3d}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="replace spectra.csv with the verified table")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    rows = list(grid())
    assert len(rows) == 2992
    path = HERE/"spectra.csv"
    if args.write:
        with path.open("w", newline="") as out:
            csv.writer(out, lineterminator="\n").writerows([HEADER]+rows)
    with path.open(newline="") as inp:
        assert list(csv.reader(inp)) == [HEADER]+[list(map(str, row)) for row in rows]
    print("Rows checked:", len(rows))
    print("Distinct (n,d):", len({(row[0], row[3]) for row in rows}))
    print("APN rows:", sum(row[5] == 0 for row in rows))
    print("APN (n,d):", len({(row[0], row[3]) for row in rows if not row[5]}))


if __name__ == "__main__":
    main()
