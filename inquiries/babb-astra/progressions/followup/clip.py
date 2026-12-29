"""Exact length-two Euler numbers for the quartic support with corner removed."""
from argparse import ArgumentParser
from math import isqrt
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'newton'))
from check import bounds, progression
from volume import boxes, euler


def supports(s, raw=False):
    """Return the two joins, in variable order x0, x1, y0, y1."""
    result = []
    for j in range(2):
        slots = [((j+k) % 2, 1 << ((j+k)*s//2 - j*s//2)) for k in range(4)]

        def project(mask):
            return tuple(sum(w for k, (i, w) in enumerate(slots)
                             if i == r and mask & (1 << k)) for r in range(2))

        pts = {project(m) for m in range(15)}
        a, b = project(15)
        u, v = (min(w for i, w in slots if i == r) for r in range(2))
        vertices = {(0, 0), (a, 0), (a, b-v), (a-u, b), (0, b)}
        assert vertices <= pts
        assert all(0 <= x <= a and 0 <= y <= b and (a-x)*v + (b-y)*u >= u*v
                   for x, y in pts)
        poly = pts if raw else vertices
        result.append([p+(0, 0) for p in poly] + [(0, 0)+p for p in poly])
    return tuple(result)


def run(s, raw=False):
    A = progression(2, s)
    clipped = supports(s)
    values = []
    for vertical in (False, True):
        full = euler(tuple(boxes(A)), vertical=vertical)
        assert full == bounds(A, vertical=vertical) == bounds(A, True, vertical)
        cut = euler(clipped, vertical=vertical)
        if s == 1 or raw:
            assert cut == euler(supports(s, raw=True), vertical=vertical)
        values.extend([full, cut])
    return tuple(values)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--raw', action='store_true',
                        help='also triangulate using every mask for all s')
    args = parser.parse_args()
    expected = {
        1: (2277, 2002, 2160, 1908),
        3: (1551150, 1534840, 1545480, 1529304),
        7: (7229692168344, 7229521919872, 7229636387712, 7229466145920),
        9: (23403298326987312, 23403277848673792, 23403291577228800, 23403271098966528),
    }
    print('s generic-full generic-clipped vertical-full vertical-clipped')
    for s, target in expected.items():
        values = run(s, raw=args.raw)
        print(s, *values, flush=True)
        assert values == target
    print('n t s threshold')
    for n, t in ((79, 36), (83, 38), (107, 49)):
        s = n - 2*t
        threshold = isqrt(1 << n)
        print(n, t, s, threshold)
        assert min(expected[s]) > threshold


if __name__ == '__main__':
    main()
