#!/usr/bin/env python3
"""Generate the forward path certificate to standard output as CSV-gzip."""

import csv
import gzip
import io
import sys
from collections import Counter
from fractions import Fraction
from math import comb, gcd


def lowbit(x):
    return x & -x


def cases():
    result = set()
    for a in range(3, 26, 2):
        for b in range(3, 10, 2):
            for length in range(2, 8):
                for u in range(1, 30):
                    if gcd(length + 1, u) == 1:
                        result.add((a, b, length, u))
    for b in range(3, 256, 2):
        U, V = 2 * b, b + 1
        for u in range(1, 20):
            q = 1 << u
            j = 1
            while (U - 1) ** j <= 12 * q * b ** (j + 2):
                j += 1
            rhs = 4 * (j + 2) * Fraction(U, U - 1) ** j
            length = 7
            while True:
                indicator = int(b == 3 and 2 ** length > 24 * q * U)
                coefficient = (b - 2 - Fraction(2 * b + 4, 2 ** length)
                               - 3 * Fraction(V, U) ** (length - 1))
                theta = Fraction(U + 1, U)
                if (2 * b - 6 + 2 * indicator) * theta ** length + q * coefficient > rhs:
                    break
                length += 1
            for i in range(2, length):
                if gcd(i + 1, u) == 1:
                    result.add((U + 1, b, i, u))
    return sorted(result)


def profile(a, b, length, q):
    """Build the pole, zero and value-one records, grouped by local terms."""
    c = lowbit(a - 1)
    U, V = 2 * b, b + 1
    g, r = gcd(a, b), gcd(a - 1, b)
    P, D, G = U ** length, a ** length, b ** length
    poles, zeros, ones = Counter(), Counter(), Counter()

    def add(target, copies, places, degree, excess, odd=0):
        assert degree % places == excess % places == 0
        if copies:
            target[degree // places, excess // places, odd] += places * copies

    def patterns(i):
        if a <= b:
            yield 1, V ** i, a ** i, 0, gcd(a, V) ** i
        else:
            for j in range(i + 1):
                x, y = b ** j, (a - 1) ** j
                w = (y - x) * (min(c * b, a - 1) - b) // (a - 1 - b)
                yield comb(i, j), x, y, w, r ** j

    for i in range(length):
        k = b ** (i + 1)
        add(poles, U ** (length - i), g ** i, q * k, a ** i, k if a == U + 1 else 0)
    h = a * D - q * b * G
    if h < 0:
        add(poles, 2, g ** length, -h, 0)
    else:
        value = min(D, h, q * G)
        add(ones, 2, g ** length, value, min(h, D) - value)
    if a - 1 == c * b:
        J = min(c, q)
        degree = q * (P - V ** length) - 2 * min(c * D, q * G)
        degree += sum(n * max(c * y, q * x) for n, x, y, _, _ in patterns(length))
        assert degree % J == 0
        add(ones, degree // J, 1, J, 1)
    extra = 0
    for i in range(length + 1):
        for copies, x, y, w, n in patterns(i):
            basic = q * b * x
            t = min(y, q * x)
            bracket = q * (a - b) if x == y and q == c and a > b else min(c * y, q * x)
            if i < length:
                common_v = g - 1 if i == length - 1 else 0
                common_d = r - 1 if i == length - 1 else 0
                rest = (b - 1) * U ** (length - 1 - i) - common_v - common_d
                add(zeros, copies * rest, n, basic, y + w)
                add(zeros, copies * common_v, n, basic + t, y + w - t)
                add(zeros, copies * common_d, n, basic, y + w + bracket)
            else:
                v = basic - a * y + t
                if v:
                    add(zeros if v > 0 else poles, copies, n, abs(v), w + bracket - t)
                elif q == c:
                    assert x == y == n == copies == 1
                    add(ones, 1, 1, bracket, bracket)
                else:
                    extra += copies * (w + bracket - n)
    M = sum(e * n for (e, _, _), n in poles.items())
    output = []
    for group in (poles, zeros, ones):
        entries = ((Fraction(w, e), e, w, k, n) for (e, w, k), n in group.items() if e > 1)
        output.append(sorted(entries, reverse=True))
    return M, extra, output


def certificate(a, b, length, u):
    q, U = 1 << u, 2 * b
    M, extra, groups = profile(a, b, length, q)
    m = max(5, min(lowbit(a - 1), q) + 2)
    if a > U:
        m = max(m, (U ** (length - 1) + 11) // 12)
    history = []
    while True:
        delta = extra if extra >= 2 * m else 0
        tame = delta == 0
        for index, entries in enumerate(groups):
            if sum(e * n for _, e, _, _, n in entries) < 2 * m:
                continue
            mass = 0
            cap = Fraction(0)
            for ratio, e, _, _, n in entries:
                mass += e * n
                if mass >= 2 * m and mass * ratio >= m:
                    cap = ratio
                    break
            if index == 2 or cap:
                tame = False
            for ratio, e, excess, k, n in entries:
                used = min(excess, e * cap.numerator // cap.denominator)
                if used and k:
                    above = sum(f * j for s, f, _, _, j in entries if 2 * s >= ratio)
                    if above < (k + 1) * m:
                        used = 0
                delta += (e - 1 + used) * n
        history += [m, delta]
        if tame or delta < M:
            return [a, b, length, u, M // 2, "T" if tame else "R", *history]
        assert delta < 2 * M
        degree = 2 * M // (2 * M - delta)
        lower = (M + degree - 1) // degree
        assert lower > m
        m = lower


if __name__ == "__main__":
    with gzip.GzipFile(filename="", mode="wb", fileobj=sys.stdout.buffer, mtime=0) as gz:
        with io.TextIOWrapper(gz, encoding="ascii", newline="") as text:
            writer = csv.writer(text, lineterminator="\n")
            writer.writerow(("A", "B", "L", "u", "letters", "end",
                             "m1", "D1", "m2", "D2", "m3", "D3", "m4", "D4"))
            for args in cases():
                row = certificate(*args)
                assert len(row) <= 14
                writer.writerow(row + [""] * (14 - len(row)))
