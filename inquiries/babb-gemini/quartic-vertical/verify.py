"""Integer verification with reverse lexicographic cost.

Adapts the minor and trace checks from ../quartic-zonotope/verify.py.
Here all present X columns are required and all present Y columns
have optional constant -1.
"""

import csv
from functools import cache
from math import factorial, gcd, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent
CASES = [
    (67, 25, 8, 1),
    (67, 29, 7, 2),
    (83, 25, 10, 1),
    (83, 35, 7, 4),
    (97, 9, 11, 2),
    (97, 10, 10, 3),
    (127, 11, 12, 5),
]


def minors(rows):
    # Append the largest row, extending every existing nonzero determinant.
    # The keys of the dictionary for row mask r are the column masks.
    size = len(rows)
    tables = [{0: 1}]
    for mask in range(1, 1 << size):
        i = mask.bit_length() - 1
        new = {}
        previous = tables[mask ^ (1 << i)]
        for j, v in enumerate(rows[i]):
            if not v:
                continue
            b = 1 << j
            for cols, d in previous.items():
                if not (cols & b):
                    sign = -1 if (cols >> (j + 1)).bit_count() & 1 else 1
                    new[cols | b] = new.get(cols | b, 0) + sign * d * v
        tables.append({c: d for c, d in new.items() if d})
    return tables


def chambers(tables):
    # The augmented determinant has the cost in its last column.
    # Its sign comes from the last nonzero cofactor, since the last
    # row has the largest cost in the reverse lexicographic order.
    full = len(tables) - 1

    @cache
    def aug(rows, cols):
        sign = 1
        remaining = rows
        while remaining:
            b = 1 << (remaining.bit_length() - 1)
            det = tables[rows ^ b].get(cols)
            if det:
                return sign if det > 0 else -sign
            remaining ^= b
            sign = -sign
        raise ArithmeticError("augmented determinant vanishes")

    for rows, table in enumerate(tables):
        for cols, det in table.items():
            pos = 0
            pending = cols
            sign = 1 if det > 0 else -1
            while pending:
                j = 1 << (pending.bit_length() - 1)
                if sign == aug(rows, cols ^ j):
                    pos |= j
                sign = -sign
                pending ^= j
            high = 0
            waiting = full ^ rows
            while waiting:
                j = waiting.bit_length() - 1
                b = 1 << j
                order = (rows >> (j + 1)).bit_count()
                if (aug(rows | b, cols) > 0) ^ (order & 1) ^ (det < 0):
                    high |= b
                waiting ^= b
            yield rows, cols, high, pos, abs(det)
    aug.cache_clear()


def transfers(rows):
    size = len(rows)
    output = []
    for i, row in enumerate(rows):
        entries = {}
        weights = [row[(i + k) % size] for k in range(4)]
        for selected in range(16):
            factor = factorial(selected.bit_count()) * prod(
                w for k, w in enumerate(weights) if selected >> k & 1
            )
            for mask in range(8):
                if mask & selected:
                    continue
                combined = mask | selected
                dest = combined >> 1
                for rowtype in (1, 2 if selected else 0):
                    for coltype in (1, 2 if combined & 1 else 0):
                        key = rowtype, coltype
                        value = -factor if coltype == 1 and not combined & 1 else factor
                        entries.setdefault(key, []).append((mask, dest, value))
        output.append(entries)
    return output


def moments(rows):
    size = len(rows)
    forward = transfers(rows)
    middle = size // 2

    @cache
    def segment(start, stop, free, allowed, present, mode):
        if stop == start:
            return tuple(int(i == j) for i in range(8) for j in range(8))
        u = 1 if free & 1 else 2 * (allowed & 1)
        v = mode if present & 1 else 0
        suffix = segment(
            start + 1, stop, free >> 1, allowed >> 1, present >> 1, mode
        )
        matrix = [0] * 64
        for a, b, weight in forward[start][u, v]:
            for k in range(8):
                matrix[8 * a + k] += weight * suffix[8 * b + k]
        return tuple(matrix)

    @cache
    def transposed(free, allowed, present, mode):
        right = segment(middle, size, free, allowed, present, mode)
        return tuple(right[8 * j + i] for i in range(8) for j in range(8))

    mask = (1 << middle) - 1

    def evaluate(I, S, P, mode):
        left = segment(0, middle, I & mask, S & mask, P & mask, mode)
        right = transposed(I >> middle, S >> middle, P >> middle, mode)
        return sum(a * b for a, b in zip(left, right))

    def release():
        transposed.cache_clear()
        segment.cache_clear()

    return evaluate, release


def straightforward(rows, I, S, P, mode):
    # Direct multiplication of the linear polynomials, independent
    # of the transfer evaluation. Integrate monomials as they grow.
    live = I | S
    terms = {0: 1}
    for j in range(len(rows)):
        if not (P >> j & 1):
            continue
        new = {}
        for key, count in terms.items():
            if mode == 1:
                new[key] = new.get(key, 0) - count
            for i, row in enumerate(rows):
                if row[j] and live >> i & 1:
                    raised = key + (1 << (4 * i))
                    m = (raised >> (4 * i)) & 15
                    new[raised] = new.get(raised, 0) + count * m * row[j]
        terms = new
    return sum(
        v
        for key, v in terms.items()
        if all(not (S >> i & 1) or (key >> (4 * i)) & 15 for i in range(len(rows)))
    )


def arithmetic_bounds(rows):
    # The absolute value bounds cover the C++ generator as well.
    full = [int(i == j) for i in range(8) for j in range(8)]
    sides = full[:]
    minor = prod(1 + sum(row) for row in rows)
    assert minor < 1 << 40
    for i, step in enumerate(transfers(rows)):
        if i == len(rows) // 2:
            sides = [int(h == j) for h in range(8) for j in range(8)]
        for A in (full, sides):
            B = [0] * 64
            for h, j, v in step[1, 1]:
                for k in range(8):
                    B[8 * k + j] += A[8 * k + h] * abs(v)
            A[:] = B
        assert max(sides) < 1 << 32
    assert sum(full[::9]) ** 2 * minor < 1 << 120


def solve(length, s):
    assert 4 <= length <= 12
    full = (1 << length) - 1
    W = [[0] * length for _ in range(length)]
    for i, row in enumerate(W):
        for h in range(4):
            row[(i + h) % length] = 1 << ((i + h) * s // length - i * s // length)
    arithmetic_bounds(W)
    cost, release = moments(W)
    value = 0
    count = 0
    for I, J, S, P, D in chambers(minors(W)):
        sides = [(S, (full ^ J) | P, 2), (full ^ I ^ S, full ^ P, 1)]
        a, b = [cost(I, *side) for side in sides]
        if length <= 7 or count % 2003 == 0:
            assert [a, b] == [straightforward(W, I, *side) for side in sides]
        value += D * a * b
        count += 1
    release()
    return value, count


def main():
    with (HERE / "cases.csv").open() as data:
        source = csv.reader(data)
        assert next(source) == ["n", "t", "length", "s", "bound", "minors"]
        rows = [tuple(map(int, r)) for r in source]
    assert [r[:4] for r in rows] == CASES
    for n, t, length, s, value, minors_count in rows:
        assert (
            1 < length < n
            and 0 < s < n
            and gcd(n, t) == gcd(n, length) == gcd(length, s) == gcd(n, 3*s) == 1
        )
        assert (length * t) % n in (s, n - s)
        assert len({h * t % n for h in range(4)}) == 4
        assert solve(length, s) == (value, minors_count)
        assert 0 <= value < 1 << 64 and value * value < 1 << n
        print(f"({n},{t})   B={value}    {minors_count} nonzero minors", flush=True)
    print(f"Verified all {len(rows)} exclusions.")


if __name__ == "__main__":
    main()
