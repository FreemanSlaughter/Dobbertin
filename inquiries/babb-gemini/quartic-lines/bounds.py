"""Effective relation bound for a four-slope support.

Call with D, four constants, then the four slopes as signed integers.
The proof of the bound is in the last section of lines.tex.
"""

import sys
from math import gcd


def relation_bound(D, constants, slopes):
    if D < 1 or len(constants) != 4 or len(slopes) != 4 or len(set(slopes)) != 4:
        raise ValueError("Give D>0, four constants and four distinct slopes")
    spread = max(slopes) - min(slopes)
    h = gcd(*(v - min(slopes) for v in slopes))
    H = max(4, D, spread, max(constants) - min(constants))
    B = spread // h
    return (1 << 25) * h * B**5 * H**2


if __name__ == "__main__":
    if len(sys.argv) != 10:
        raise SystemExit("usage: python3 bounds.py D c0 c1 c2 c3 b0 b1 b2 b3")
    data = list(map(int, sys.argv[1:]))
    print(relation_bound(data[0], data[1:5], data[5:]))
