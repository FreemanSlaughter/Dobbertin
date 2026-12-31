"""Generate the cyclic multidegree tests by a transfer matrix."""

import csv
from functools import cache
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
STATES = list(product(range(3), repeat=3))


def step_matrix():
    matrix = [[0] * 27 for _ in STATES]
    for i, (a, b, c) in enumerate(STATES):
        for exponents in product(range(3 - a), range(3 - b), range(3 - c), range(3)):
            r, s, t, u = exponents
            if not sum(exponents) or not a + r:
                continue
            mult = factorial(sum(exponents)) // prod(map(factorial, exponents))
            j = STATES.index((b + s, c + t, u))
            matrix[i][j] += mult if a + r == 2 else -mult
    return matrix


STEP = step_matrix()
SPARSE = [[(j, v) for j, v in enumerate(row) if v] for row in STEP]
DEGREES = list(map(sum, STATES))


@cache
def coefficient(length, total):
    weights = [(i + 1) * total // length - i * total // length for i in range(length)]
    matrix = STEP
    for weight in weights[:-1]:
        out = []
        for row in matrix:
            x = [0] * 27
            for j, entry in enumerate(row):
                if entry:
                    raised = entry << (weight * DEGREES[j])
                    for k, m in SPARSE[j]:
                        x[k] += raised * m
            out.append(x)
        matrix = out
    return sum(matrix[i][i] << (weights[-1] * d) for i, d in enumerate(DEGREES))


def candidates(n, t):
    for length in range(2, n // 5 + 1):
        total = min(length * t % n, -length * t % n)
        if gcd(length, total) == 1 and 5 * (3 * length + 6 * total) < 4 * n:
            yield coefficient(length, total), length, total


def main():
    with (HERE.parent / "quartic-progressions" / "remaining.csv").open() as source:
        pairs = [(int(row["n"]), int(row["t"])) for row in csv.DictReader(source)]
    winners, pending = [], []
    for n, t in pairs:
        value, length, total = min(candidates(n, t), default=(1 << n, 0, 0))
        if value * value < 1 << n:
            winners.append((n, t, length, total, value))
        else:
            pending.append((n, t))
    for filename, header, rows in (
        ("bounds.csv", ("n", "t", "length", "s", "bound"), winners),
        ("remaining.csv", ("n", "t"), pending),
    ):
        with (HERE / filename).open("w", newline="") as output:
            writer = csv.writer(output, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(rows)
        print(filename, len(rows))


if __name__ == "__main__":
    main()
