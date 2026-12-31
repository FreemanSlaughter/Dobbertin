#!/usr/bin/env python3
"""Optional floating-point search for the shared matrices.

Write one row for each base-weight triple, crossing order and sample
of the four multiplicities. The verifier reconstructs all four costs
from the integer matrices, independently of this optimization.
"""
from itertools import combinations_with_replacement, permutations
import csv
import sys

import numpy as np
from generate import act, row_power, scale_single


def table(d, perm):
    weights = [tuple(1 << (x + int(j in perm[:i]))
                     for j, x in enumerate(d)) + (1,) for i in range(4)]
    powers = np.stack([row_power(w) for w in weights])
    tensor = np.zeros((4,) + (3,)*6)
    for a, b, c, g, u, v in np.ndindex(tensor.shape[1:]):
        k = 2-a-b-c
        if k >= 0:
            tensor[:, a, b, c, g, u, v] = powers[:, k, g, u, v]
    return tensor


def entry(tensor, ratios):
    _, G = scale_single(tensor, np.array(ratios), 3)
    transformed = tensor
    out = []
    for j, mat in enumerate(G):
        H = np.rint(mat*2**18)
        out.extend(map(int, H.ravel()))
        transformed = act(transformed, H, j+3)
        transformed = act(transformed, np.linalg.inv(H).swapaxes(1, 2), j)
    costs = np.log2(np.sum(transformed.reshape(4, -1)**2, axis=1))
    return [*np.ceil(costs*65536+1e-7).astype(int), *out]


def main():
    dst = csv.writer(sys.stdout, lineterminator="\n")
    dst.writerow(["ds", "db", "da", "first", "second", "third",
                  "c0", "c1", "c2", "c3"] + ["g"+str(i) for i in range(27)])
    for abc in combinations_with_replacement(range(6), 3):
        d = abc[::-1]
        for perm in permutations(range(3)):
            if any(d[i] == d[i+1] and perm.index(i) > perm.index(i+1)
                   for i in (0, 1)):
                continue
            tensor = table(d, perm)
            for corner in range(5):
                ratios = [.1+.6*(j == corner) for j in range(4)]
                dst.writerow([*d, *perm, *entry(tensor, ratios)])


if __name__ == "__main__":
    main()
