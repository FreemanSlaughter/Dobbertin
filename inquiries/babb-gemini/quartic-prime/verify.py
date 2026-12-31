"""Exact arithmetic for the prime-degree relation theorem."""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement, permutations
from math import comb, gcd

if not __debug__:
    raise RuntimeError("Run without -O")

BASE_PRECISION = 1024
QUARTETS = {
    (-1, 0, 0, 1): set(),
    (-2, 0, 0, 2): {0, 1, 2},
    (-2, 0, 1, 1): {0, 1, 2},
    (-1, -1, 1, 1): {0},
    (-3, 0, 0, 3): {1, 2},
    (-3, 0, 1, 2): {0, 1, 2},
    (-3, 1, 1, 1): {1, 2},
    (-2, -1, 1, 2): {0, 1, 2},
}


def simplex():
    """Find feasible residues from exact endpoints of the constrained simplex."""
    quartets = set()
    for w in combinations_with_replacement(range(-3, 4), 4):
        if sum(w) or not 1 <= sum(map(abs, w)) // 2 <= 3:
            continue
        key = min(w, tuple(-v for v in reversed(w)))
        quartets.add(key)
        integers, halves = set(), set()
        for perm in set(permutations(w)):
            # Compute each coefficient as a negative prefix rather than a suffix.
            C = [-sum(perm[:j]) for j in range(1, 5)]
            length = max(C) - min(C)
            assert 0 < length <= sum(map(abs, w)) // 2
            left = Fraction(sum(C), 32) + Fraction(7 * min(C), 8)
            right = Fraction(sum(C), 32) + Fraction(7 * max(C), 8)
            assert left <= min(C) + Fraction(length, 8)
            assert right >= max(C) - Fraction(length, 8)
            for j in range(2 * min(C), 2 * max(C) + 1):
                if not left <= Fraction(j, 2) <= right:
                    continue
                for correction in (0, 1, -1):
                    residue = Fraction(j + correction, 2) - sum(C)
                    if residue.denominator == 1:
                        (halves if correction else integers).add(int(residue) % 3)
        assert integers == QUARTETS[key] and halves == {0, 1, 2}
        for c in range(15):
            if gcd(c, *w) > 1 or c % 3 in integers:
                continue
            assert (
                key == (-1, 0, 0, 1)
                or (key == (-1, -1, 1, 1) and c % 3 != 0)
                or (key == (-3, 1, 1, 1) and c % 3 == 0)
            )
    assert quartets == QUARTETS.keys()
    assert Fraction(3, 4) * 4 == 3
    return len(quartets)


def constants():
    M = BASE_PRECISION
    delta = Fraction(1, M)
    assert 10 * (M + 1) < 6 * M**2
    assert Fraction(243, 2) ** 2 < 2**14
    assert Fraction(144, 25) ** 2 < 2**6
    for c in range(16384 + 1):
        if c <= 14:
            a = Fraction(1, 64)
            span = c * a / 2  # T >= 2
            tau = 0
            assert span <= Fraction(7, 64)
        else:
            L = (c + 63) // 64
            a, span, tau = Fraction(L, c), 0, Fraction(1, 2 * L)
            assert Fraction(1, 64) <= a <= Fraction(1, 15)
            assert 0 < tau <= Fraction(1, 2)
        assert 14 * (a + delta) + 6 * (span + 2 * delta) < 1
        # Uniform estimate over the whole stated boxes for the two targets.
        tau_error = (3 + tau) * delta / (a - delta)
        assert tau + tau_error < 1
        budget = 2 * delta + (span * tau_error + 2 * delta * (tau + tau_error)) / 3
        assert budget < Fraction(1, 96)
    assert 2 * delta + delta * (Fraction(1, 8) + 2 * delta) / (
        Fraction(1, 64) - delta
    ) == Fraction(1, 96)
    assert Fraction(31, 96) + Fraction(1, 96) == Fraction(1, 3)
    assert 1 - 3 * Fraction(31, 96) == Fraction(1, 32)


def betti(ell, span):
    """Raw Wan–Zhang expansion and parity form from independent degree series."""
    raw = [1] + [0] * ell
    for d, count in ((2, 2 * span), (3, 2 * ell)):
        for _ in range(count):
            for j in range(1, ell + 1):
                raw[j] += d * raw[j - 1]
    codim = 2 * (ell + span)
    degree = 4**span * 9**ell
    result = 0
    for j in range(ell + 1):
        coefficient = sum(
            (-1) ** k * comb(codim + j, k) * raw[j - k] for k in range(j + 1)
        )
        result += degree * coefficient - ((-1) ** j if j else 0)
    shifted = sum(
        comb(2 * span + j - k - 1, j - k) * comb(2 * ell + k - 1, k) * 2**k
        for j in range(ell, -1, -2)
        for k in range(j + 1)
    )
    assert result == ell % 2 + degree * shifted
    assert result - 1 <= Fraction(243, 2) ** ell * Fraction(144, 25) ** span
    return result


def binary_targets():
    """Exact error boxes for every small constant and both signs."""
    eta = Fraction(1, 16384)
    assert 10 * 16385 < 6 * 16384**2

    def error(a, t):
        return (2 + t) * eta / (a - eta)

    a = Fraction(1, 104)
    lo, hi = Fraction(21, 50), Fraction(29, 50)
    for c in range(1, 15):
        targets = [c + lo, 0, hi, lo]
        assert c - targets[0] + targets[3] == 0
        assert (2 + c) * eta < 1
        assert error(a, hi) < Fraction(1, 50)
        assert 14 * (a + eta) + 6 * (a * max(targets) + 2 * eta) < 1

    a = Fraction(1, 64)
    for c in range(-12, 13, 3):
        j = max(0, c) // 3
        k, m = divmod(max(0, -c), 2)
        m += k
        targets = [Fraction(2, 5) + j, 0, Fraction(3, 5) + k, Fraction(3, 5) + m]
        assert c - 3 * targets[0] + targets[2] + targets[3] == 0
        assert j + max(k, m) <= 6
        bounds = [(t % 1 - error(a, t), t % 1 + error(a, t)) for t in targets if t]
        assert Fraction(1, 4) < bounds[0][0] <= bounds[0][1] < Fraction(1, 2)
        assert min(x for x, y in bounds[1:]) > Fraction(1, 2)
        assert max(y for x, y in bounds[1:]) < Fraction(3, 4)
        assert max(y for x, y in bounds) - min(x for x, y in bounds) < Fraction(1, 4)
        assert 14 * (a + eta) + 6 * (a * max(targets) + 2 * eta) < 1
    a, A, B = Fraction(1, 104), Fraction(1, 390), Fraction(11, 3900)
    for c in range(1, 15):
        lifts = [0, A, c * a + B, A + B]
        assert c * a + lifts[0] - lifts[1] - lifts[2] + lifts[3] == 0
        assert (c + 6) * eta < 1


def cone():
    """The chart proof uses affine inequalities. Test them on each vertex."""
    q = Fraction(1, 4)
    m = 2 * q
    vertices = [(0, 0), (0, q / 4), (q / 8, q / 4), (q / 5, q / 5)]
    for r, s in vertices + [(q / 16, q / 8)]:
        t = r + s
        A, B = q + r, q + s
        C = A + B
        a = q - r - 2 * s
        b = q - s
        h = q - r
        d = q + r
        e = m - 2 * s
        f = m - r - s
        g = m + r - s
        assert 0 <= a <= b <= h <= d <= e <= f <= m
        assert b == a + t and d == b + t
        assert a + A == e and b + A == g
        assert a + m + A == 1 - 2 * s and d + m + A == 1 + 2 * r
        assert m + a <= e + A <= g + A <= m + d
        assert 1 - 2 * s + A >= 1
        assert a + C == b + m and b + C == d + m
        assert a + m + C >= 1
        assert 1 - 2 * s <= e + C <= g + C <= 1 + 2 * r
        assert 1 - 2 * s + C >= 1
        assert d + t <= e
        assert m - 2 * t >= d
        assert h - B == -t and f - B == a and m - B == b and m - B + b == e
        if (r, s) not in vertices:
            assert 0 < a < b < h < d < e < f < m
            assert d + t < e and m - 2 * t > d


def chart_constants():
    M = 8192
    D = Fraction(1, M)
    T = Fraction(1, 104)
    A = Fraction(1, 390)
    B = Fraction(11, 3900)
    assert 10 * (M + 1) < 6 * M * M
    assert B - A - 2 * D == Fraction(49, 3993600) > 0
    assert (A - D) / (T + D) - Fraction(1, 4) == Fraction(49, 62220) > 0
    R = (A + D) / (T - D) - Fraction(1, 4)
    S = (B + D) / (T - D) - Fraction(1, 4)
    assert R == Fraction(1999, 60660) and S == Fraction(18187, 303300) < Fraction(1, 16)
    assert 2 * R + 3 * S == Fraction(74551, 303300) < Fraction(1, 4)
    assert (14 + 6 * (14 + Fraction(5, 16))) * (T + D) == Fraction(828563, 851968) < 1
    print("PASS parallelogram target bounds")


def one(L, r, s):
    assert L % 4 == 0 and 0 < r < s < L // 16 and 2 * r + 3 * s < L // 4
    q = L // 4
    m = L // 2
    A = q + r
    B = q + s
    C = A + B
    a = q - r - 2 * s
    b = q - s
    h = q - r
    d = q + r
    e = m - 2 * s
    f = m - r - s
    assert 0 < a < b < h < d < e < f < m

    def P(t):
        turn, u = divmod(t, L)
        return turn + int(
            a <= u < b or m + a <= u < m + d or e <= u < m + r - s or L - 2 * s <= u < L
        )

    def X(t):
        return (t // m) % 2

    active = {}
    offsets = (0, A, B + L, C)
    for i in range(L):
        t = i % m
        mask = set()
        values = [P(i + j) for j in offsets]
        assert min(values) == values[0]
        if a <= t < d:
            assert values[0] == values[-1]
        for side in range(2):
            row = [X(i + side * B + j) for j in offsets]
            assert 0 < sum(row) < 4
            for j, v in enumerate(row):
                if row.count(v) == 1:
                    mask.add((side, j))
        assert ((0, 0) in mask) == (h <= t < f)
        assert ((0, 3) in mask) == (t < b)
        assert ((1, 0) in mask) == (t < a or t >= f)
        assert ((1, 3) in mask) == (b <= t < e)
        assert all(j in (0, 3) for z, j in mask)
        active[i] = {
            side * L + (i + offsets[j]) % L
            for side, j in mask
            if values[j] == values[0]
        }
    # Verify the exact two rounds of private columns from the proof.
    for rnd in (0, 1):
        counts = Counter(j for row in active.values() for j in row)
        for i in list(active):
            t = i % m
            if rnd == 0:
                if t < a:
                    col = L + i
                elif b <= t < d:
                    col = L + (i + C) % L
                elif d <= t < f:
                    col = i
                else:
                    continue
            else:
                if a <= t < b:
                    col = (i + C) % L
                else:
                    assert f <= t < m
                    col = L + i
            assert col in active[i] and counts[col] == 1
            del active[i]
    assert not active


def main():
    constants()
    table_size = simplex()
    binary_targets()
    cone()
    chart_constants()
    count = 0
    for L in (128, 192, 256, 384, 512):
        for r in range(1, L // 16):
            for s in range(r + 1, L // 16):
                if 2 * r + 3 * s < L // 4:
                    one(L, r, s)
                    count += 1
    assert count == 822
    print("Checked binary targets, the chart cone and", count, "scaled configurations.")
    for ell in (*range(1, 33), 47, 71, 100):
        for span in (1, 5, 23, 91, 1025):
            betti(ell, span)
    print(
        f"Checked {table_size} balanced lists, all target budgets and both Betti formulas."
    )


if __name__ == "__main__":
    main()
