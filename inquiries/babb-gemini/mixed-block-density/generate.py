#!/usr/bin/env python3
"""Regenerate the polynomial coefficient certificate in the binomial basis."""

import csv
import sys


def evaluate(length, sign, b):
    u = 2 * b
    v = b + 1
    p = u ** length
    g = b ** length
    a = u + (1 if sign == "+" else -1)
    d = a ** length
    s = sum(u ** (length - 1 - i) * a ** i for i in range(length))
    common = 2 * b * (p - 2 * g) + p - (4 * b - 2) * s
    if sign == "-":
        return common - 4 * b * v ** (length - 1) - 2 * b * (b - 1)
    return (common - 2 * v ** length - p + (a - 5) * d
            - 2 * (b - 1) * a ** (length - 1) - 2 * b * v + 4 * g)


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(("length", "sign", "base", "c0", "c1", "c2", "c3", "c4"))
    for length in (2, 3):
        for sign in ("-", "+"):
            base = 5 if (length, sign) == (2, "-") else 3
            values = [evaluate(length, sign, base + i) for i in range(5)]
            row = [length, sign, base]
            while values:
                row.append(values[0])
                values = [y - x for x, y in zip(values, values[1:])]
            out.writerow(row)


if __name__ == "__main__":
    main()
