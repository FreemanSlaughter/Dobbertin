"""Independent class counts for the exhaustive degree-35 APN power test.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

With an optional file of decimal exponents, one per line, also compare its set
with the expected positive answers in the base-row normalization.
"""
from itertools import product
from math import gcd
from pathlib import Path
import sys

N = 35
P, H, R, M = 122921, 8727391, 3937, 2**35 - 1


def rotate(d, modulus):
    return min((d << j) % modulus for j in range(N))


def orbit(d, modulus):
    return min(rotate(d, modulus), rotate(pow(d, -1, modulus), modulus))



def chinese(a, b, m, n):
    return a + m * ((b - a) * pow(m, -1, n) % n)


def check_subfield(n, tail):
    """Evaluate powers directly on the full field with binary arithmetic."""
    m = (1 << n) - 1
    f = m + 1 + tail
    def mul(a, b):
        x = 0
        while b:
            if b & 1:
                x ^= a
            a <<= 1
            b >>= 1
            if a > m:
                a ^= f
        return x
    x = 1
    powers = [0] + [1] * m
    good = set()
    for d in range(1, m + 1):
        x = mul(x, 2)
        assert (x == 1) == (d == m)
        powers = [mul(t, a) for a, t in enumerate(powers)]
        image = {powers[i] ^ powers[i+1] for i in range(0, m, 2)}
        if len(image) == (m + 1)//2:
            good.add(d % m)
    assert {pow(d, -1, m) for d in good} == {(2*d) % m for d in good} == good
    assert m - 1 in good and not good & {0, 1}
    return good


def standard():
    """Return every standard residue, including both directions and shifts."""
    exponents = {
        (1 << 17) + 3,
        (1 << 17) + (1 << 26) - 1,
        M - 1,
        sum(1 << (7*j) for j in range(1, 5)) - 1,
    }
    for j in range(1, N):
        if gcd(j, N) == 1:
            exponents.add(1 + (1 << j))
            exponents.add(1 + (1 << (2*j)) - (1 << j))
    return {(a << i) % M for d in exponents for a in (d, pow(d, -1, M)) for i in range(N)}


def main():
    assert H == 71*P and R == 31*127 and M == H*R
    for q in [31, 71, 127, P]:
        assert all(q % j for j in range(2, q) if j*j <= q)
    for q in [71, P]:
        assert next(j for j in range(1, 36) if pow(2, j, q) == 1) == N
    a, b = check_subfield(5, 5), check_subfield(7, 3)
    assert (len(a), len(b)) == (25, 77)
    eligible = {chinese(x, y, 31, 127) for x, y in product(a, b)}
    assert len(eligible) == 1925
    # Inversion fixes exactly the rotation classes containing square roots of 1.
    roots = {chinese(x % 71, y % P, 71, P) for x, y in product([1, -1], repeat=2)}
    fixed = {rotate(t, H) for t in roots}
    assert fixed == {1, 26889, 338783, 367739}
    raw = 70 * (P - 1) * len(eligible)
    rows = (70 * (P - 1)//N + len(fixed)) // 2
    lifts = rows * len(eligible)
    classes = (raw//N + len(fixed))//2
    assert (raw, rows, lifts, classes) == (16563470000, 122922, 236624850, 236621002)
    print("eligible residues", raw)
    print("base rows", rows, "lifts", lifts, "classes", classes)
    print("inversion-fixed base rows", *sorted(fixed))
    print("input labels", (H - 1)//(2*N))
    powers = standard()
    assert all(d % R in eligible and gcd(d, M) == 1 for d in powers)
    rotations = {rotate(d, M) for d in powers}
    global_reps = {orbit(d, M) for d in powers}
    normalized = {d for d in powers if d % H == orbit(d, H)}
    assert (len(powers), len(rotations), len(global_reps), len(normalized)) == (1855, 53, 27, 28)
    assert {orbit(d, M) for d in normalized} == global_reps
    dob = sum(1 << (7*j) for j in range(1, 5)) - 1
    assert {d for d in normalized if orbit(d, M)==orbit(dob, M)} == {532709634, 23258835798}
    print("standard residues", len(powers), "rotations", len(rotations), "classes", len(global_reps))
    print("standard lifts", len(normalized))
    for d in sorted(normalized, key=lambda x: (x % H, x % R)):
        print(d, d % H, d % R, orbit(d, M))
    if len(sys.argv) == 2:
        observed = [int(x) for x in Path(sys.argv[1]).read_text().splitlines()]
        assert len(observed) == len(normalized) and set(observed) == normalized
        print("matched all standard lifts")
    else:
        assert len(sys.argv) == 1


if __name__ == "__main__":
    main()
