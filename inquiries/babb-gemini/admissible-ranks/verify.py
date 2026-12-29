#!/usr/bin/env python3
"""Independent Python audit using the ratio x/(x+1) and Zech logarithms."""

import argparse
import csv
from array import array
from collections import Counter, defaultdict
from functools import cache
from math import gcd
from multiprocessing import get_context
from pathlib import Path

if not __debug__:
    raise RuntimeError("Assertions are required. Run without -O.")
HERE = Path(__file__).resolve().parent
TAILS = (0, 0, 3, 3, 3, 5, 3, 3, 29, 17, 9, 5, 83, 27, 43, 3, 45, 9, 39, 39, 9, 5, 3, 33, 27)


def divs(n):
    return [m for m in range(2, n) if n % m == 0]


def orbit(d, n):
    modulus = (1 << n) - 1
    bases = [d]
    if gcd(d, modulus) == 1:
        bases.append(pow(d, -1, modulus))
    return {(b << i) % modulus for b in bases for i in range(n)}


def logs(n):
    q = 1 << n
    f = q + TAILS[n]
    log = array("I", [q]) * q
    a = 1
    for e in range(q - 1):
        assert a and log[a] == q
        log[a] = e
        a <<= 1
        if a >= q:
            a ^= f
    assert a == 1
    # Every nonzero residue is a power of the unit T, hence this is a field.
    return log


@cache
def subfield(m):
    """Compute every residue directly, without a gcd or subfield sieve."""
    M = (1 << m) - 1
    log = logs(m)
    exp = [0] * M
    for x in range(1, M + 1):
        exp[log[x]] = x
    pairs = [(log[x], log[x + 1]) for x in range(2, M, 2)]
    good = set()
    for d in range(M):
        seen = {1}
        for a, b in pairs:
            y = exp[(a * d) % M] ^ exp[(b * d) % M]
            if y in seen:
                break
            seen.add(y)
        else:
            good.add(d)
    return good


def admissible(n):
    M = (1 << n) - 1
    g = 3 if n % 2 == 0 else 1
    tests = [((1 << m) - 1, subfield(m)) for m in reversed(divs(n))]
    # Enumerate the entire interval, using the first congruence for speed.
    r, good = tests[0]
    selected = set()
    for d in range(g, M, g):
        if d % r in good and gcd(d, M) == g and all(d % s in t for s, t in tests[1:]):
            selected.add(d)
    for d in sorted(selected):
        if d in selected:
            group = orbit(d, n)
            assert min(group) == d and group <= selected
            selected -= group
            yield d
    assert not selected


def prepare(n):
    """Index nonzero values modulo Frobenius, ratios modulo inversion as well."""
    global M, zech, index, lengths, inputs
    q = 1 << n
    M = q - 1
    log = logs(n)
    zech = array("I", [0]) * M
    for x in range(2, q):
        zech[log[x]] = log[x ^ 1]
    del log
    index = array("I", [q]) * q
    lengths = []
    inputs = defaultdict(list)
    for a in range(M):
        if index[a] != q:
            continue
        b = a
        period = 0
        while True:
            index[b] = len(lengths)
            period += 1
            b = 2 * b % M
            if b == a:
                break
        lengths.append(period)
        if a and index[M - a] >= index[a]:
            # If inverse is conjugate, the orbit on unordered pairs is half as long.
            if index[M - a] == index[a]:
                assert period % 2 == 0
                period //= 2
            inputs[period].append((a, zech[a]))
    assert sum(t * len(L) for t, L in inputs.items()) == q // 2 - 1
    index[M] = len(lengths)  # extra orbit for derivative zero
    lengths.append(1)
    assert sum(lengths) == q


def ratio_rank(d):
    """z=T^a, v=(1+z^d)/(1+z)^d. No evaluation of x^d or (x+1)^d."""
    mod, Z, I = M, zech, index
    sizes = [0] * len(lengths)
    sizes[I[0]] = 1
    for t, group in inputs.items():
        for a, b in group:
            w = (d * a) % mod
            label = I[(Z[w] - d * b) % mod] if w else I[mod]
            sizes[label] += t
    W = two = 0
    for s, h in zip(sizes, lengths):
        if s:
            k, r = divmod(s, h)
            assert not r
            if k & 1:
                W += h
            if k == 2:
                two += h
    return W, two


def check(row):
    n, d, _, W, N2 = row
    actual = ratio_rank(d)
    assert actual == (W, N2), (n, d, actual, W, N2)
    return True


def direct_spectrum(n, d):
    """Return the full histogram without using ratio or Frobenius orbits."""
    M = (1 << n) - 1
    log = logs(n)
    exp = [0] * M
    for a in range(1, M + 1):
        exp[log[a]] = a
    values = Counter([1])
    for a in range(2, M, 2):
        values[exp[(d * log[a]) % M] ^ exp[(d * log[a + 1]) % M]] += 1
    histogram = Counter(values.values())
    assert sum(i * h for i, h in histogram.items()) == 1 << (n - 1)
    return histogram, values[0], values[1]


def rank_of(histogram):
    return sum(h for i, h in histogram.items() if i % 2)


def cubic_completion():
    from fractions import Fraction

    def rem(x, y):
        while x.bit_length() >= y.bit_length():
            x ^= y << (x.bit_length() - y.bit_length())
        return x

    def mul(x, y):
        z = 0
        while x:
            if x & 1:
                z ^= y
            y <<= 1
            x >>= 1
        return rem(z, f)

    def evaluate(x):
        a = 1
        for bit in bin(d)[2:]:
            a = mul(a, a)
            if bit == "1":
                a = mul(a, x)
        return a

    assert Fraction(1501, 4374) + Fraction(7920, 1 << 16) + Fraction(9724, 1 << 32) < Fraction(1, 2)
    with (HERE / "cubic.csv").open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == ["m", "tail", "x", "y"]
        cases = [tuple(map(int, row)) for row in rows]
    assert [m for m, *_ in cases] == [m for m in range(2, 16) if m % 3 and m not in (2, 5)]
    for m, tail, x, y in cases + [(2, 3, None, None), (5, 9, None, None)]:
        n = 2 * m
        q = 1 << n
        assert 0 < tail < q
        f = q + tail
        z = 2
        for i in range(1, n + 1):
            z = mul(z, z)
            if i < n and n % i == 0:
                a, b = f, z ^ 2
                while b:
                    a, b = b, rem(a, b)
                assert a == 1
        assert z == 2
        d = pow(m, -1, 3) * ((q - 1) // 3) - 1

        def delta(a):
            return evaluate(a) ^ evaluate(a ^ 1)

        if x is None:
            assert len({delta(i) for i in range(0, q, 2)}) == q // 2
        else:
            assert 0 <= x < q and 0 <= y < q and (x ^ y) > 1 and delta(x) == delta(y)
    print("Cubic character completion checked for all nine residual cases.", flush=True)


def check_examples():
    from fractions import Fraction
    from math import comb, factorial

    assert direct_spectrum(9, 77) == ({1: 216, 3: 4, 6: 3, 10: 1}, 3, 10)
    assert rank_of(direct_spectrum(9, 7)[0]) == 212
    hist, _, r1 = direct_spectrum(9, 15)
    assert rank_of(hist) == 210 and r1 == 4
    for m in range(2, 9):
        s = 1 << m
        for k in range(1, s + 2) if m <= 6 else (1, 3, 5, 7, 9, 11, s + 1):
            g = gcd(k, s + 1)
            h = (s + 1) // g
            r0 = s // 2 - 1 + comb(g - 1, 2) + (h - 1) * comb(g, 2)
            W = comb(h - 1, 2) + 1 - 2 * (h % 3 == 0) + r0 % 2
            observed, zeros, _ = direct_spectrum(2 * m, k * (s - 1))
            assert (W, r0) == (rank_of(observed), zeros)
            if m == 8 and k in (3, 5, 7):
                assert W == 32642
        for j in range(1, m):
            for sign in [1, -1]:
                ki = 1 - sign * (1 << j)
                if gcd(ki, s + 1) != 1:
                    continue
                k = pow(ki, -1, s + 1)
                h = 1 << gcd(m, j)
                L = gcd(1 + (1 << j), s - 1)
                P = s * (s - 1) // 2
                B = 1 + (h - 2) * L // 2
                expected = Counter([s // 2])
                if h == 2:
                    expected[1] += P
                else:
                    assert P % (L * B) == 0
                    expected[1] += P - P // L
                    expected[B] += P // (L * B)
                observed, _, r1 = direct_spectrum(2 * m, 1 + k * (s - 1))
                assert expected == observed and r1 == s // 2, (m, j, k)
    for m, d, i, k, r, h, L, B, W in [
        (6, 457, 4, 37, 8, 8, 9, 28, 1792),
        (8, 3857, 5, 137, 16, 16, 17, 120, 30720),
        (8, 7399, 2, 200, -8, 2, 3, 1, 32640),
    ]:
        s = 1 << m
        assert d == ((1 + k * (s - 1)) << i) % (s * s - 1)
        assert (1 - pow(k, -1, s + 1) - r) % (s + 1) == 0
        assert h == 1 << gcd(abs(r).bit_length() - 1, m)
        assert L == gcd(1 + abs(r), s - 1) and B == 1 + (h - 2) * L // 2
        assert rank_of(direct_spectrum(2 * m, d)[0]) == W
    assert 256**2 - 124 * 256 - 35 > 0
    assert all(r - r % 2 >= Fraction(2, 7) * comb(r, 2) for r in (0, 1, 3, 7))
    polynomial = [Fraction(1)]
    for p in [Fraction(1, 6)] + [Fraction(1, 9)] * 3:
        polynomial = [(1 - p) * x + p * y for x, y in zip(polynomial + [0], [0] + polynomial)]
    assert sum(polynomial) == 1 and sum(i * x for i, x in enumerate(polynomial)) == Fraction(1, 2)
    assert sum(polynomial[1::2]) == Fraction(1501, 4374)
    assert polynomial[2] == Fraction(52, 729)
    weight = 3 * sum(comb(4, k) * 2 ** (k - 1) for k in range(1, 5))
    assert (weight * 66, weight * 81 + 4) == (7920, 9724)
    tol = Fraction(7920, 2**20) + Fraction(9724, 2**40)
    assert Fraction(1, 3) + tol < Fraction(1501, 4374) < Fraction(39, 100) - tol
    for a in range(2):
        for b in range(4):
            ell, c = a + b, 1 + a + 2 * b
            D = 2**ell * 3**c
            denom = 2**a * 3**c
            assert Fraction(2 + ell * D, denom) <= 66
            assert Fraction(1 + 5 * D, denom) <= 81
    for m, d, r in [(10, 87381, 2), (11, 873813, 3)]:
        M = (1 << (2 * m)) - 1
        assert (d << r) % M == pow(m, -1, 3) * (M // 3) - 1
    print(
        "Circle counts, secant spectra, n=9 examples and character constants checked.", flush=True
    )


def unfiltered16():
    prepare(16)
    runs = {min(orbit((1 << t) - 1, 16)) for t in range(1, 16)}
    candidates = set(range(1, M))
    best = 0
    while candidates:
        d = candidates.pop()
        group = orbit(d, 16)
        candidates.difference_update(group)
        if min(group) not in runs:
            W, _ = ratio_rank(d)
            if W < 32768:
                best = max(best, W)
    assert best == 32642
    print("Degree-16 unfiltered non-APN nonrun maximum checked.", flush=True)


def check_paper(n, rows, nr, best):
    from fractions import Fraction

    W, d, N = best
    apn = sum(2 * r[3] == 1 << n for r in rows)
    columns = [n, len(rows), apn, len(nr)]
    if nr:
        y = round(Fraction(W * 10**6, 1 << n))
        columns += [d, W, N, f"0.{y:06d}"]
    else:
        columns += ["--"] * 4
    line = " & ".join(map(str, columns)) + " " + chr(92) * 2
    assert (HERE / "ranks.tex").read_text().splitlines().count(line) == 1, line
    if n == 21:
        assert {x for w, x, _ in nr if w == W} == {521, 577}
    if n == 8:
        assert max(w for _, _, t, w, _ in rows if t and w < 128) == 100


def census(jobs, degrees):
    with (HERE / "ranks.csv").open(newline="") as f:
        stream = csv.reader(f)
        assert next(stream) == ["n", "d", "run", "W", "N2"]
        table = defaultdict(list)
        for rec in stream:
            row = tuple(map(int, rec))
            assert len(row) == 5
            table[row[0]].append(row)
    assert sorted(table) == [n for n in range(4, 25) if divs(n)]
    assert sum(map(len, table.values())) == 26305
    for n in sorted(table):
        if degrees and n not in degrees:
            continue
        rows = table[n]
        assert [r[1] for r in rows] == list(admissible(n))
        runs = {min(orbit((1 << t) - 1, n)) for t in range(1, n)}
        assert all(run == int(d in runs) for _, d, run, _, _ in rows)
        prepare(n)
        if jobs == 1 or n <= 16:
            assert all(map(check, rows))
        else:
            with get_context("fork").Pool(jobs) as pool:
                assert all(pool.imap_unordered(check, rows, chunksize=8))
        nr = [(w, d, z) for _, d, run, w, z in rows if not run and 2 * w < 1 << n]
        best = max(nr, default=(None, None, None))
        check_paper(n, rows, nr, best)
        print(
            f"n={n} verified {len(rows)} classes, {len(nr)} non-APN nonruns, "
            f"maximum (W,d,N2)={best}",
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=6, help="Use 1 on a system without fork")
    parser.add_argument(
        "--degrees", nargs="+", type=int, choices=[n for n in range(4, 25) if divs(n)]
    )
    args = parser.parse_args()
    assert args.jobs > 0
    cubic_completion()
    check_examples()
    if not args.degrees or 16 in args.degrees:
        unfiltered16()
    census(args.jobs, args.degrees)
