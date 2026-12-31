"""Emit the closed-form constants and first sufficient odd dimensions."""

import csv
import sys


def first(a, b=1):
    n = 3
    while b * b * (1 << n) <= a * a:
        n += 2
    return n


def rows():
    yield [
        "m",
        "pairs",
        "group",
        "cap",
        "B2",
        "B3",
        "C2",
        "C3",
        "n_exclude",
        "n_rank",
        "n_two",
        "n_cap",
    ]
    for m in range(5, 32, 2):
        N = m * m
        alt = m & (m + 1) == 0
        M = N - (2 if alt else int(m % 4 == 1))

        def B(j):
            u = j - 1
            t = 2 * j * u
            D = (2 * m * m) ** u * (t + 1)
            H1 = u * (3 * m - 2) + t
            H2 = (H1 * H1 + u * ((m - 1) ** 2 + (2 * m - 1) ** 2) + t * t) // 2
            return D * (1 + H2)

        x = 4 * m**4 + 12 * m**3 + 2 * m * m + 3 * m
        y = 32 * m**6 + 96 * m**5 + 64 * m**4 + 84 * m**3 + 8 * m * m + 6 * m
        yield [
            m,
            N,
            "A" if alt else "S",
            M,
            B(2),
            B(3),
            x,
            y,
            first(x),
            first(25 * (9 * x + y), 17),
            first(3 * (8 * x + y)),
            first(B(M) - (1 + (M == N)), 1 + (M == N)),
        ]


if __name__ == "__main__":
    csv.writer(sys.stdout, lineterminator="\n").writerows(rows())
