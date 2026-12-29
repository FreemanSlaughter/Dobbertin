"""Independent checks for the rank and maximum theorems for two negative blocks."""

import sys

sys.dont_write_bytecode = True
if not __debug__:
    raise SystemExit("Run with assertions enabled.")

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, product
from math import comb, factorial, gcd

import bounds
import finite


def nine_distribution():
    # Count all model permutations by their actual fixed masks.
    fixed = Counter(
        sum((i == x) << i for i, x in enumerate(p)) for p in permutations(range(9))
    )
    hist = Counter()
    for bits in range(512):
        if bits.bit_count() % 2:
            continue
        for m, size in fixed.items():
            hist[(m & ~bits).bit_count()] += size
    total = factorial(9) * 256
    assert sum(hist.values()) == total
    assert hist[9] == 1 and hist[8] == 0 and hist[2] > 0
    for j in range(10):
        value = sum(count * comb(r, j) for r, count in hist.items())
        assert (1 << j) * factorial(j) * value == total * (1 + int(j == 9))
    odd = sum(v for k, v in hist.items() if k % 2)
    assert F(odd, total) == F(45877, 145152)
    assert F(hist[2], total) == F(10869, 143360)
    print(f"All {total:,} signed permutation choices agree with the sharp bounds.")


def rotations(word):
    return word[1:] + word[:1]


def normalize(word):
    return tuple(bit ^ word[0] for bit in word)


def linear_solutions(coefficient, modulus, rhs):
    """Solve coefficient*x = rhs modulo modulus, including nonunits."""
    g = gcd(coefficient, modulus)
    if rhs % g:
        return ()
    step = modulus // g
    first = pow(coefficient // g, -1, step) * (rhs // g) % step
    return range(first, modulus, step)


def leading(A, B, u, word, modulus):
    """Ratios of initial solutions, in the original coordinates."""
    n = len(word)
    use_first = A**n > (1 << u) * B**n
    opposite = [word[i] != word[(i + u) % n] for i in range(n)]
    if not any(opposite):
        # Build the row cycle, leaving one equation for the last check.
        def extend(x, i):
            j = (i + u) % n
            c = B << ((i + u) // n)
            if j == 0:
                if (A * x[i] + c * x[0]) % modulus == 0:
                    yield tuple(x)
                return
            for y in linear_solutions(c, modulus, -A * x[i]):
                x[j] = y
                yield from extend(x, j)

        for first in range(modulus):
            yield from extend([first] + [0] * (n - 1), 0)
        return

    # Remove opposite edges and solve the remaining chains without division
    # by a nonunit in the residue ring.
    start = opposite.index(True)

    def chains(x, k):
        if k == n:
            yield tuple(x)
            return
        i = (start + (-u if use_first else u) * k) % n
        j = (i + u) % n
        weight = B << ((i + u) // n)
        if use_first:
            c, rhs, slot = A, -weight * x[j], i
        else:
            c, rhs, slot = weight, -A * x[i], j
        if opposite[i]:
            rhs = 0
        for v in linear_solutions(c, modulus, rhs):
            x[slot] = v
            yield from chains(x, k + 1)

    yield from chains([0] * n, 0)


def permute_labels(dimension, u, A, B):
    """Compute signs directly on all the leading groups and normal-basis clusters."""
    q = 1 << u
    big, small = sorted((A**dimension, q * B**dimension), reverse=True)
    N = (1 << (dimension - 1)) * big - (-1) ** dimension * small
    order = abs(A**dimension - (-1) ** dimension * q * B**dimension)
    eta = (u * pow(u, -1, dimension) - 1) // dimension
    step = -eta % u
    permutation = {}
    changes = 0
    for word in product((0, 1), repeat=dimension):
        if word[0]:
            continue
        dest = normalize(rotations(word))
        even = any(word) and big == q * B**dimension
        m = B**dimension if even else (A**dimension if any(word) else order)
        count = 0
        for root in leading(A, B, u, word, m):
            dst = root[1:] + (root[0] * 2 % m,)
            # The small cluster has a normal basis over F2. Frobenius
            # therefore rotates its u-bit labels.
            for w in range(q if even else 1):
                v = ((w << step) & (q - 1)) | (w >> (u - step))
                permutation[word, root, w] = (dest, dst, v)
                changes += word[1]
                count += 1
        assert count == (big if any(word) else order)
    assert len(permutation) == N and changes == (1 << (dimension - 2)) * big
    assert changes % 2 == 0
    sign = bounds.sign(permutation)
    assert sign == (
        -1
        if (A**dimension == big and u == 2) or (A**dimension < big and A % 8 == 3)
        else 1
    )
    return N


def small_permutations():
    checks = letters = 0
    for dimension in range(3, 7):
        for u in range(2, 8):
            if gcd(dimension, u) > 1:
                continue
            for A in range(3, 24, 4):
                for B in range(1, 18, 2):
                    if (1 << (dimension - 1)) * max(
                        A**dimension, (1 << u) * B**dimension
                    ) > 25000:
                        continue
                    letters += permute_labels(dimension, u, A, B)
                    checks += 1
    print(f"Checked {checks} full permutations on {letters:,} leading labels.")


if __name__ == "__main__":
    bounds.check()
    nine_distribution()
    small_permutations()
    finite.check()
