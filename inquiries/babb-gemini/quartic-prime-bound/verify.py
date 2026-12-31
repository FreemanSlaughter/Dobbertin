#!/usr/bin/env python3
"""Exact arithmetic for weighted degrees and compression. No floating point."""
from bisect import bisect_left
from fractions import Fraction as Q
from itertools import permutations, product
from math import isqrt

if not __debug__:
    raise SystemExit("Run without -O to verify every assertion.")


A = Q(4115, 1000)


def ceildiv(x, y):
    return -(-x // y)


def root2(e, scale):
    """Largest integer u with u/scale <= 2^(1/e)."""
    if e == 1:
        return 2 * scale
    lo, hi = scale, 2 * scale
    target = 2 * scale**e
    while hi > lo + 1:
        u = (hi + lo) // 2
        if u**e <= target:
            lo = u
        else:
            hi = u
    assert lo**e <= target < (lo + 1)**e
    return lo


def allowance(e):
    if e >= 128:
        return Q(107, 10)
    j = e.bit_length() - 1
    return Q(37, 10) + j + Q(e - (1 << j), 1 << j)


def coefficients():
    scale = 1 << 80
    for e in range(1, 401):
        # Lower and upper powers of theta, on the same binary grid.
        u = root2(e, scale)
        lo = hi = scale
        H = scale
        for _ in range(e):
            lo = (lo * u) // scale
            assert lo > scale
            H = ceildiv(H * (2*hi - scale), lo - scale)
            hi = ceildiv(hi * (u + 1), scale)
        assert lo <= 2 * scale <= hi
        # C_e^2 <= (H/scale)^2 / 2^(e-1).
        shift = max(0, H.bit_length() - 80)
        top = ceildiv(H, 1 << shift)
        exponent = A*e - allowance(e) + e - 1 + 160 - 2*shift
        assert top**(2*exponent.denominator) < 1 << exponent.numerator
    assert A > Q(37, 10)
    assert 400 * (A + 6) - allowance(400) > 3989 and 3**2 > 2**3
    assert all(0 <= allowance(e+1) - allowance(e) < A for e in range(1,400))
    return 400


def upper_grid():
    scale = 1 << 48
    root = isqrt((scale * scale) // 2) + 1
    assert 2*(root-1)**2 <= scale**2 < 2*root**2
    powers = [scale]
    for _ in range(64):
        powers.append(ceildiv(powers[-1] * root, scale))
    # lower[i] <= scale * 2^(i/grid), by induction.
    grid = 1 << 14
    base = root2(grid, scale)
    lower = [scale]
    for _ in range(2 * grid):
        lower.append(lower[-1] * base // scale)
    assert all(a < b for a, b in zip(lower, lower[1:]))
    values = {}
    for i, j in product(range(33), repeat=2):
        exact_upper = scale + powers[i] + powers[i+j]
        index = bisect_left(lower, exact_upper)
        assert lower[index] >= exact_upper
        values[i,j] = A + 4*i + 2*j + 4*Q(index, grid)
    return values


def angular_integral():
    values = upper_grid()
    scale = 10**15
    total = 0
    parts = tails = 0
    for i, j in product(range(33), repeat=2):
        B = values[i,j]
        if max(i,j) < 32:
            # Two triangles of area 1/8 with common ascending-axis intercepts.
            edge = 8 * values[i+1,j] * values[i,j+1]
            for corner in [B, values[i+1,j+1]]:
                total += scale // (edge * corner)
                parts += 1
        else:
            value = 1 / B
            if i < 32:
                value -= 1 / (B + 4)
            if j < 32:
                value -= 1 / (B + 2)
            total += (scale * value) // 64
            tails += 1
    assert (parts,tails) == (2048,65)
    bound = Q(1988, 10**6)
    assert Q(total,scale) > bound
    P = 3989
    weights = [Q(37,10)] + [Q(1)]*7
    R = sum(w * 2**j for j, w in enumerate(weights))
    assert sum(weights) == Q(107,10) and R == Q(2577,10)
    assert (P + 4*sum(weights))*bound - Q(12,64*P)*R > 8
    return total, parts, tails


def slabs():
    lower_log = sum(Q(1,i*2**i) for i in range(1,17))
    assert lower_log > Q(693,1000)
    coefficient = Q(417,100)
    assert 2 < coefficient * Q(693,1000)**2
    values = []
    for p, P in [(137,18769), (131,40000)]:
        assert 0 < p <= 400 and p < P and P > p*A
        R, a = Q(P,4), A/4
        v1 = (R**4 - (R-a*p)**4)/(4*a)
        v2 = R*p**3/3 - a*p**4/4
        volume = 96 * (v1/12 - coefficient*v2)
        assert volume > 16*P**3
        values.append((p,P,(10**6*volume)//(16*P**3)))
    return values


def shape_checks():
    """Unweighted chamber determinants and a rational specialization identity."""
    count = 0
    for order in permutations(range(4)):
        rows = [[(a == k) - (b == k) for k in (1,2,3)]
                for b, a in zip(order, order[1:])]
        x, y, z = rows
        det = sum(x[j]*(y[(j+1)%3]*z[(j+2)%3] - y[(j+2)%3]*z[(j+1)%3])
                  for j in range(3))
        assert abs(det) == 1
        count += 1
    for e in range(1,25):
        for theta in [Q(5,4), Q(7,5), Q(2)]:
            h = [Q(1)] + [Q(0)] * e
            for j in range(e):
                w = theta**j
                for i in range(1,e+1):
                    h[i] += w * h[i-1]
            prod = Q(1)
            for i in range(1,e+1):
                prod *= (theta**(e+i-1)-1)/(theta**i-1)
            assert h[-1] == prod
            count += 1
    return count


if __name__ == "__main__":
    print("Coefficient inequalities", coefficients())
    print("Chamber and symmetric polynomial checks", shape_checks())
    print("Lower sum scaled by 10^15, triangles, tails", angular_integral())
    print("Slab p, P and floor(10^6 volume/(16 P^3))", slabs())
