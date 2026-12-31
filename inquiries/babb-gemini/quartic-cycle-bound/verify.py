"""Verify the coefficient bounds by multiplication in a truncated ring."""

import csv
from collections import Counter
from functools import cache
from hashlib import sha256
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions, run without -O")

HERE = Path(__file__).resolve().parent
ORIGINAL = "dbc88f63150a9d3d0fd678b9238772662160f588e816b647aafd58bc1cf574ae"


@cache
def bound(length, s):
    # Rows are multiplied as ordinary polynomials in a truncated ring.
    # Keep at most 7 variables alive and extract early where possible.
    P = {0: 1}
    radix = [3**j for j in range(length)]
    for i in range(length):
        L = Counter()
        for k in range(4):
            j = (i + k) % length
            L[radix[j]] += 1 << (((i + k) * s) // length - (i * s) // length)
        T = P
        P = {}
        while T:
            R = {}
            for x, c in T.items():
                for r, a in L.items():
                    if x // r % 3 < 2:
                        v = x + r
                        R[v] = R.get(v, 0) + c * a
            T = {v: a for v, a in R.items() if a}
            for v, a in T.items():
                P[v] = P.get(v, 0) + a
        if i >= 3:
            r = radix[i]
            Q = {}
            for x, c in P.items():
                d = x // r % 3
                if d and c:
                    v = x - d * r
                    Q[v] = Q.get(v, 0) + (1 if d == 2 else -1) * c
            P = {v: a for v, a in Q.items() if a}
    result = 0
    for x, c in P.items():
        for r in radix[:3]:
            c *= (0, -1, 1)[(x // r) % 3]
        result += c
    assert result > 0
    return result


def load(path, names):
    with (HERE / path).open() as data:
        rows = csv.reader(data)
        assert next(rows) == names
        values = [tuple(map(int, r)) for r in rows]
    assert all(len(r) == len(names) for r in values)
    assert values == sorted(values)
    return values


def main():
    covered = load("bounds.csv", ["n", "t", "length", "s", "bound"])
    pending = load("remaining.csv", ["n", "t"])
    by_pair = {r[:2]: r[2:] for r in covered}
    assert len(by_pair) == len(covered) == 125
    assert len(pending) == 104
    pairs = sorted(list(by_pair) + pending)
    assert len(set(pairs)) == 229
    original = "n,t\n" + "".join(f"{n},{t}\n" for n, t in pairs)
    assert sha256(original.encode()).hexdigest() == ORIGINAL
    trials = 0
    for n, t in pairs:
        assert all(n % p for p in range(2, isqrt(n) + 1)) and n >= 67
        assert 0 < 2 * t < n and gcd(n, t) == 1
        choices = []
        for length in range(2, n // 5 + 1):
            residue = length * t % n
            s = min(residue, n - residue)
            if gcd(length, s) != 1 or 15 * length + 30 * s >= 4 * n:
                continue
            trials += 1
            assert 1 < length < n and 0 < s < n and gcd(length, n) == 1
            value = bound(length, s)
            if value * value < 1 << n:
                choices.append((value, length, s))
        if choices:
            value, length, s = min(choices)
            assert by_pair[n, t] == (length, s, value)
        else:
            assert (n, t) in pending
    assert trials == 605 and bound.cache_info().currsize == 119
    assert max(n for n, _ in pending) == 127
    print(f"{trials} comparisons, {bound.cache_info().currsize} distinct multidegrees")
    print(f"{len(covered)} exclusions, {len(pending)} pairs still to test")
    print("Highest remaining degree", max(n for n, _ in pending))


if __name__ == "__main__":
    main()
