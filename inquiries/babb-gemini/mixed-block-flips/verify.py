#!/usr/bin/env python3
"""Independent arithmetic and forward traversal of the local coefficient test."""

from collections import Counter
from csv import reader
from itertools import combinations
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")

ROOT = Path(__file__).resolve().parent


def comparison_grid():
    """Bound j by Bernoulli and find the last eligible interval backwards."""
    required = {}
    pell = []
    for d in range(3, 512, 2):
        for c in range(d + 1, 2 * d, 2):
            low, high = 0, d
            while high - low > 1:
                mid = (low + high) // 2
                if c ** mid < 2 * d ** mid:
                    low = mid
                else:
                    high = mid
            for j in range(low, 0, -1):
                m = d ** j
                disc = 2 * d * m - c ** (j + 1)
                if disc > 2 * m:
                    break
                if disc < -2 * m:
                    continue
                assert m < c ** j < 2 * m and disc != 0
                if j == 1 and abs(disc) == 2:
                    assert gcd(c, d) == 1
                    pell.append((c, d))
                    continue
                required[c, d, j] = disc
    assert pell == [(4, 3), (10, 7), (24, 17), (58, 41), (140, 99), (338, 239)]
    assert len(required) == 1590
    return required


def odd_binomial(r, h):
    """Legendre valuation, converting negative upper arguments first."""
    if h < 0:
        return False
    if r < 0:
        r = h - r - 1
    return h <= r and (r.bit_count() == h.bit_count() + (r - h).bit_count())


def verify_terms(c, d, j, disc, direction):
    """Traverse the congruences in the opposite direction from generate.py."""
    # The i-th site contributes h_i * advance[i] + t_i * order[i].
    order = [pow(c, i) * pow(d, j - i) for i in range(j + 1)]
    first, last = order[0], order[-1]
    advance = [b - a for a, b in zip(order, order[1:] + [2 * first])]
    assert all(0 < b < a for a, b in zip(order, advance))
    step = advance[-1]
    count = 0
    partial = []

    def permitted(n, h, t):
        if t > 0:
            return t != 1 or h != 0 or comb(c, 2) % 2 == 1
        return odd_binomial(direction * n - 1, h - 1)

    def traverse(i, value, available):
        nonlocal count
        if i == j:
            degree = c * closing + final_h - value
            if degree >= 0 and degree * last == available:
                if permitted(closing, final_h, degree):
                    record = partial + [(closing, final_h, degree)]
                    assert record == [(0, 1, 0)] * j + [(-1, d + 2, 0)]
                    count += 1
            return
        assert available >= last - order[i]
        maximum = available - (last - order[i + 1])
        for t in range(1 + maximum // order[i]):
            lhs = value + t
            bound = (maximum - t * order[i]) // advance[i]
            for n in range((lhs - bound + c - 1) // c, lhs // c + 1):
                h = lhs - c * n
                if permitted(n, h, t):
                    partial.append((n, h, t))
                    traverse(i + 1, d * n + h, available - h * advance[i] - t * order[i])
                    partial.pop()

    for k in range(1, 1 + (2 * first) // abs(disc)):
        closing = k if disc > 0 else -k
        balance = 3 * first - disc * closing
        for final_h in range((balance - last + first) // step + 1):
            available = balance - step * final_h
            if available < 2 * last - first and not permitted(closing, final_h, 0):
                continue
            traverse(0, 2 * (d * closing + final_h) - 3, available)
    assert count == (direction == 1 and c == d + 1 and disc < 0)
    return str(count)


def certificate():
    grid = comparison_grid()
    tally = Counter()
    deepest = longest = 0
    with (ROOT / "coefficients.csv").open(encoding="ascii", newline="") as stream:
        rows = reader(stream)
        assert next(rows) == "C,D,j,sign,depth,forward,reverse".split(",")
        for row in rows:
            c, d, j, sign, depth = map(int, row[:5])
            disc = grid.pop((c, d, j))
            assert sign == (1 if disc > 0 else -1)
            assert depth == (2 * d ** j) // abs(disc)
            forward = verify_terms(c, d, j, disc, 1)
            reverse = verify_terms(c, d, j, disc, -1) if j >= 2 else "-"
            assert row[5:] == [forward, reverse]
            tally[forward, reverse] += 1
            deepest, longest = max(deepest, depth), max(longest, j)
    assert not grid
    assert (longest, deepest) == (354, 47047)
    assert tally == {("1", "0"): 255, ("0", "-"): 176, ("0", "0"): 1159}
    print("1,590 forward and 1,414 reverse comparisons, and six Pell cases passed.")


# Series in X over F_2 are bit strings. The full precision exceeds the
# largest required coefficient by at least ten terms in this audit.
PRECISION = 48
MASK = (1 << PRECISION) - 1


def product(a, b):
    v = 0
    while b:
        bit = b & -b
        v ^= a << (bit.bit_length() - 1)
        b ^= bit
    return v & MASK


def power(a, e):
    out = 1
    while e:
        if e % 2:
            out = product(out, a)
        a = product(a, a)
        e //= 2
    return out


def inverse(a):
    assert a & 1
    b = 1
    for t in range(1, PRECISION):
        if (product(a, b) >> t) & 1:
            b ^= 1 << t
    return b


def resolve_tie(a, b):
    # Solve (1+H)^b = (1+X)^a by lifting one bit at a time.
    rhs = power(3, a)
    h = 1
    for t in range(1, PRECISION):
        if ((power(h, b) ^ rhs) >> t) & 1:
            h ^= 1 << t
    assert power(h, b) == rhs
    return h ^ 1


def substitute(poly, x):
    y = 0
    while poly:
        bit = poly & -poly
        y ^= power(x, bit.bit_length() - 1)
        poly ^= bit
    return y


def prepare(a, b, reverse):
    # Each list gives X^h * [Y^h] D(X,Y) for the four possible h.
    transition = {}
    unit = []
    ties = 2 if reverse else resolve_tie(a, b)
    H = 2
    for j in range(1 if reverse else 7):
        odd = sum(1 << h for h in range(1, PRECISION, 2))
        deriv = (H & odd) >> 1
        unit.append(inverse(H >> 1))
        coeff = product(deriv, unit[-1])
        p, r, s = (b + 1, b, a) if reverse else (a - 1, a, b)
        numerator = (power(H ^ 1, p) ^ 1) >> 1
        denominator = (power(H ^ 1, r) ^ 1) >> 1
        div = inverse(denominator)
        series = []
        for h in range(4):
            nh = numerator if h == 0 else (comb(s, h) % 2) << (h - 1)
            for t in range(1, h + 1):
                if comb(s, t) % 2:
                    nh ^= series[-t] << (t - 1)
            series.append(product(div, nh))
        if reverse:
            # Derivative of the factor (1+X)^(-B) in the reverse row.
            coeff = product(coeff, inverse(1 ^ H))
        transition[j] = tuple(product(coeff, y) for y in series)
        H = substitute(ties, H)
    return transition, unit


def trace_mask(q, ell, edges, cube, matrix, inverse_slot):
    # Cut just after the last chosen increase. Keep h in {0,1,2,3}.
    # For each initial h, transfer its row vector through all blocks.
    e = len(edges)
    first_slot = ell - 1 - edges[-1]
    T = inverse_slot[first_slot]
    d0, d1 = 3, 0
    if cube:
        T = power(T, 3)
    elif edges[0] != 0:
        T = product(T, inverse_slot[first_slot + 1])
        d0 = 2
    elif e == 1:
        d0 = q + 1
    else:
        d0 = d1 = 1
    rows = [1, 2, 4, 8]
    for i, ends in enumerate(edges):
        ties = (ends - edges[i - 1] - 1) % ell
        factor = matrix[ties]
        if i == 0:
            factor = tuple(product(T, u) for u in factor)
        d = d0 if i == 0 else d1 if i == 1 else 0
        image = [0] * 4
        for r, bits in enumerate(rows):
            incoming = q * r if i == 0 else r
            for h in range(4):
                degree = h + d - incoming
                assert degree < PRECISION - 10
                if degree >= 0 and (factor[h] >> degree) & 1:
                    image[h] ^= bits
        rows = image
    return sum((row >> i) & 1 for i, row in enumerate(rows)) % 2


def phases():
    # Work with actual position masks, including the empty infinity list
    # whenever only the binary factors are present.
    checks = masks = 0
    for a in (3, 5, 7, 9, 13, 15, 17, 21, 25, 27, 37, 53, 61, 99, 137):
        for b in (3, 5, 7, 9, 11, 15, 21, 31):
            diff = (a - b) % 4 == 2
            for reverse in (True, False):
                rows, units = prepare(a, b, reverse)
                for ell in range(3, 8):
                    for u in range(1, 6):
                        if gcd(ell, u) != 1:
                            continue
                        q = 2 ** u
                        beta = diff if q == 2 else int(q == 4)
                        value = 0
                        observed = 0
                        cube = q > 2 and ell % 2 == 1
                        if reverse:
                            degree = q * a ** ell - (b + 1) ** ell
                            if degree > 0:
                                value = beta
                                observed = degree // 2 + trace_mask(
                                    q, ell, tuple(range(ell)), cube, rows, units)
                                masks += 1
                        else:
                            max_weight = a - 1
                            if max_weight > q * b:
                                value += int(a % 8 in (3, 5))
                            if max_weight ** 2 > q * b ** 2:
                                value += (ell - 1) * (a % 4 == 3)
                            for j in range(1, ell + 1):
                                degree = max_weight ** j - q * b ** j
                                if degree <= 0:
                                    continue
                                value += beta * comb(ell, j)
                                for edges in combinations(range(ell), j):
                                    observed += degree // 2 + trace_mask(
                                        q, ell, edges, cube, rows, units)
                                    masks += 1
                        assert value % 2 == observed % 2, (a, b, ell, u, reverse)
                        checks += 1
    print(f"Shift formula checked on {checks:,} settings and {masks:,} infinity factors.")


def examples():
    for a, b, ell, q, reverse, count in (
            (5, 3, 3, 2, False, 167),
            (3, 3, 3, 2, False, 189),
            (11, 3, 3, 2, False, 764),
            (5, 5, 3, 4, True, 517)):
        m = (2 ** ell - 2) * b ** ell
        if reverse:
            m += 2 * max(0, b ** ell - q * a ** ell)
            m += max(0, q * a ** ell - (b + 1) ** ell)
        else:
            m *= q
            m += 2 * max(0, q * b ** ell - a ** ell)
            for s in range(1, ell + 1):
                m += comb(ell, s) * max(0, (a - 1) ** s - q * b ** s)
        assert m == 2 * count
        assert min(q, (b + 1) & (-b - 1) if reverse else (a - 1) & (1 - a)) == 2
    assert 2 * 3 ** 2 - 4 ** 2 == 2
    assert 6 ** 3 < 2 * 5 ** 3 and 6 ** 4 > 2 * 5 ** 4
    assert comb(3, 3) % 2 and not comb(4, 3) % 2


if __name__ == "__main__":
    certificate()
    phases()
    examples()
