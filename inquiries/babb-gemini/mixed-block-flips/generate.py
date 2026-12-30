#!/usr/bin/env python3
"""Generate the finite comparison for the geometric flip character."""

import csv
import sys

LIMIT = 511


def cases():
    for d in range(3, LIMIT + 1, 2):
        for c in range(d + 1, 2 * d, 2):
            j = 1
            x, y = d, c
            while y < 2 * x:
                deviation = 2 * d * x - c * y
                if abs(deviation) <= 2 * x:
                    yield c, d, j, deviation
                if deviation < 0:
                    break
                x *= d
                y *= c
                j += 1


def possible(c, d, j, deviation, reverse=False):
    """Reconstruct candidate records backwards, starting at the closing row."""
    m = d ** j
    sizes = [m]
    for i in range(j):
        sizes.append((sizes[-1] // d) * c)
    sizes.append(2 * m)
    steps = [y - x for x, y in zip(sizes, sizes[1:])]
    assert all(0 < w < s for s, w in zip(sizes, steps))
    depth = 2 * m // abs(deviation)
    active = []

    def descend(i, n, h, quota, closing):
        # quota already pays for h at i. Each earlier row costs at
        # least its step, whose sum is sizes[i]-m.
        if quota < sizes[i] - m:
            return
        for t in range(3):
            remaining = quota - t * sizes[i]
            if remaining < sizes[i] - m:
                break
            if t == 0:
                exponent = (-n if reverse else n) - 1
                if h == 0 or (h - 1) & ~exponent:
                    continue
            if t == 1 and h == 0 and c % 4 == 0:
                continue
            active.append((n, h, t))
            value = c * n + h - t
            if i == 0:
                if value == closing:
                    assert remaining == 0
                    yield tuple(reversed(active))
            else:
                top = (remaining - sizes[i - 1] + m) // steps[i - 1]
                for r in range(value % d, top + 1, d):
                    yield from descend(i - 1, (value - r) // d, r,
                                       remaining - steps[i - 1] * r, closing)
            active.pop()

    for k in range(1, depth + 1):
        n = k if deviation > 0 else -k
        quota = 3 * m - k * abs(deviation)
        top = (quota - sizes[j] + m) // steps[j]
        for h in range(top + 1):
            yield from descend(j, n, h, quota - h * steps[j], 2 * (d * n + h) - 3)


def main():
    data = csv.writer(sys.stdout, lineterminator="\n")
    data.writerow(["C", "D", "j", "sign", "depth", "forward", "reverse"])
    for c, d, j, dev in cases():
        if j == 1 and abs(dev) == 2:
            continue
        positive = list(possible(c, d, j, dev))
        expected = [(0, 1, 0)] * j + [(-1, d + 2, 0)]
        assert positive == ([tuple(expected)] if dev < 0 and c == d + 1 else [])
        negative = list(possible(c, d, j, dev, True)) if j > 1 else []
        assert not negative
        data.writerow([c, d, j, 1 if dev > 0 else -1, 2 * d ** j // abs(dev),
                       len(positive), len(negative) if j > 1 else "-"])


if __name__ == "__main__":
    main()
