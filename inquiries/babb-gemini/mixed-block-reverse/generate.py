#!/usr/bin/env python3
"""Generate sample threshold certificates with exact integers."""

from csv import writer
from sys import stdout


EXAMPLES = (
    (3, 1, 3, 3), (3, 2, 3, 3), (3, 2, 3, 5),
    (3, 4, 3, 5), (3, 5, 3, 11), (4, 1, 5, 3),
    (5, 2, 9, 3), (5, 3, 3, 9), (7, 4, 5, 9),
    (9, 5, 7, 27), (13, 6, 11, 15), (17, 4, 13, 7),
)


def certificate(order, shift, a, b):
    q = 1 << shift
    m = 2 * b * ((2 * b) ** (order - 1) - b ** (order - 1))
    m += 2 * max(b ** order - q * a ** order, 0)
    m += max(q * a ** order - (b + 1) ** order, 0)
    h, r = a + b, 2 * (a + b) + 1
    total = 1 + (b + 1) ** order + q * a ** order
    bounds = []
    for j in range(1, 10):
        total += (order + 1 + (2 * r) ** ((j + 1) * order)
                  * 3 ** ((2 * j - 1) * (order + 2 * shift))
                  * (2 * h) ** (2 * order * (j - 1)))
        if j in (3, 5, 9):
            factor = 9 if j == 3 else (1500 if j == 5 else 1000000)
            bounds.append(((factor * total) ** 2).bit_length())
    return order, shift, a, b, m // 2, *bounds


if __name__ == "__main__":
    out = writer(stdout, lineterminator="\n")
    out.writerow(("ell", "u", "A", "B", "letters", "n390", "n317", "n316061"))
    for args in EXAMPLES:
        out.writerow(certificate(*args))
