"""Euler bounds for joins of boxes. See README.md for the derivation."""
from functools import cache
from math import gcd, factorial, isqrt
from itertools import combinations
from pathlib import Path
import csv
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def progression(length, offset):
    # Rows of A index coordinate pairs, columns index equations.
    A = [[0]*length for _ in range(length)]
    for j in range(length):
        for k in range(4):
            A[(j+k) % length][j] += 1 << ((j+k)*offset//length - j*offset//length)
    return A


def subsets(mask):
    part = mask
    while True:
        yield part
        if not part:
            return
        part = (part-1) & mask


def bounds(A, reverse=False, vertical=False):
    """Return the signed Euler characteristic after removing one line per pair."""
    l = len(A)
    full = (1 << l)-1
    choices = [[(i, x) for i, x in enumerate(row) if x] for row in A]

    @cache
    def bits(mask):
        return tuple(i for i in range(l) if mask & (1 << i))

    @cache
    def det(rows, cols):
        if not rows:
            return 1
        bit = rows & -rows
        r = bit.bit_length()-1
        return sum((-1)**i * A[r][j] * det(rows ^ bit, cols ^ (1 << j))
                   for i, j in enumerate(bits(cols)) if A[r][j])

    @cache
    def moments(rows):
        # Expand the selected widths. The running product gains a factor
        # k on the kth use of a column, implementing the factorial integral.
        result = [0]*(1 << l)
        counts = [0]*l
        indices = bits(rows)

        def extend(i, factor, used):
            if i == len(indices):
                result[used] += factor
                return
            for col, value in choices[indices[i]]:
                counts[col] += 1
                extend(i+1, factor * counts[col] * value, used | (1 << col))
                counts[col] -= 1

        extend(0, 1, 0)
        return result

    @cache
    def optional(mask):
        return tuple(subsets(mask))

    # For vertical cuts all included y widths have constant term -1.
    # Subset differences of the ordinary moment tables implement these
    # constant terms in one transform. Keep the generic-line path separate.
    shifted = None

    def optional_widths(mask):
        nonlocal shifted
        if shifted is None:
            shifted = [moments(r).copy() for r in range(full+1)]
            for i in range(l):
                bit = 1 << i
                for r in range(full+1):
                    if r & bit:
                        shifted[r] = [a-b for a, b in zip(shifted[r], shifted[r ^ bit])]
        return shifted[mask]

    def integral(common, active, fixed, free):
        if (common | active).bit_count() < fixed.bit_count():
            return 0
        if vertical and active:
            assert not common
            table = optional_widths(active)
            return sum(table[fixed | extra] for extra in optional(free))
        # The active widths have the form L_i - 1. Each fixed column has
        # to occur, each free column may occur, remaining ones are zero.
        result = 0
        for omit in optional(active):
            use = (common | active) ^ omit
            if use.bit_count() < fixed.bit_count():
                continue
            table = moments(use)
            part = sum(table[fixed | extra] for extra in optional(free))
            result += -part if omit.bit_count() & 1 else part
        return result

    groups = [[sum(1 << j for j in J) for J in combinations(range(l), k)]
              for k in range(l+1)]
    # A concrete integer objective suffices. We check every reduced
    # cost and every active multiplier for nonvanishing.
    delta = [1 << (80*(l-1-i if reverse else i)) for i in range(l)]
    total = 0
    for group in groups:
        for I in group:
            common = full ^ I
            for J in group:
                d = det(I, J)
                if not d:
                    continue
                # Cramer's rule for det(A_IJ) * gamma.
                gamma = []
                positive = 0
                for r, i in enumerate(bits(I)):
                    g = sum((-1)**(r+c)*det(I^(1 << i), J^(1 << j))*delta[j]
                            for c, j in enumerate(bits(J)))
                    assert g
                    if (g > 0) == (d > 0):
                        positive |= 1 << i
                    gamma.append((i, g))
                fixed_x = 0
                for j in bits(full ^ J):
                    cost = d*delta[j] - sum(g*A[i][j] for i, g in gamma)
                    assert cost
                    if (cost > 0) == (d > 0):
                        fixed_x |= 1 << j
                fixed_y = full ^ J ^ fixed_x
                # A vertical cut retains all x variables and makes every
                # remaining y variable optional (Gemini, quartic-vertical).
                if vertical:
                    x = integral(common | positive, 0, fixed_x, J)
                    if not x:
                        continue
                    y = integral(0, common | (I ^ positive), fixed_y, J)
                else:
                    x = integral(common, positive, fixed_x, J)
                    if not x:
                        continue
                    y = integral(common, I ^ positive, fixed_y, J)
                total += abs(d)*x*y
    moments.cache_clear()
    det.cache_clear()
    return total


def open_cases():
    """Record inconclusive bounds separately from exclusion certificates."""
    for n, t, l, s, expected in (
            (83, 25, 10, 1, 3426158170138),
            (83, 35, 7, 4, 3442667359814),
            (127, 11, 12, 5, 17312546290465277692)):
        assert min(l*t % n, -l*t % n) == s and gcd(l, s) == 1
        value = bounds(progression(l, s), reverse="--reverse" in sys.argv)
        assert value == expected and value > isqrt(1 << n)
        print(n, t, l, s, value, isqrt(1 << n), flush=True)


def check():
    # Diagonal A gives independent plane curves of degrees 2 through l+1.
    for l in range(1, 6):
        A = [[(i+2) if i == j else 0 for j in range(l)] for i in range(l)]
        assert bounds(A) == factorial(l)*factorial(l+1)
    for l, s in [(2, 3), (3, 1), (4, 3), (5, 2)]:
        A = progression(l, s)
        assert bounds(A) == bounds(A, reverse=True)
    path = Path(__file__).with_name("bounds.csv")
    with path.open() as stream:
        rows = list(csv.reader(stream))
    assert rows[0] == ["n", "t", "ell", "s", "bound"]
    for row in rows[1:]:
        n, t, l, s, expected = map(int, row)
        assert 2 <= l < n and min(l*t % n, -l*t % n) == s and gcd(s,l) == 1
        result = bounds(progression(l, s), reverse='--reverse' in sys.argv)
        print(n, t, result, flush=True)
        assert result == expected and 0 <= result and result*result < 1 << n


if __name__ == "__main__":
    if "--open" in sys.argv:
        open_cases()
    else:
        check()
