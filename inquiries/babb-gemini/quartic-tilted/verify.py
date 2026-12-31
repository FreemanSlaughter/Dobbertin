"""Check the dyadic cover for a proposed table, independent of its lifting proof.

The mask calculation adapts quartic-short-projection/verify.py.
"""
import csv
from itertools import product
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions required. Run without -O.")

ROOT = Path(__file__).resolve().parent
CANDIDATES = {3: 8500, 5: 17500, 7: 19208, 11: 84700, 13: 123032,
              17: 40000, 19: 40000}


def eligible(h, limit):
    for r in range(3, h+1, 2):
        if h % r == 0:
            p = next(i for i in range(2, r+1) if r % i == 0)
            bound = CANDIDATES.get(p, p * (500 if p <= 41 else 180))
            if r * bound > limit:
                return False
    return True


def check_cover(limit):
    allowed = [h for h in range(1, 189) if eligible(h, limit)]
    # The uncertainty is h for odd differences and 2h for even differences.
    masks = []
    for depth in range(15):
        n = 1 << depth
        half = []
        for i in range(n+1):
            radius = 2 - i % 2
            mask = 0
            for h in allowed:
                displacement = (h*i+n) % (2*n) - n
                if 1000*(abs(displacement)+radius*h) < 498*n:
                    mask |= 1 << (h-1)
            half.append(mask)
        masks.append(half + half[-2:0:-1])
    nodes = [(0,0,0,0)]
    levels = [[0,0,0,0] for _ in masks]
    witness = [0]*189
    children = tuple(product(range(2),repeat=3))
    while nodes:
        d,x,y,z = nodes.pop()
        assert d <= 14
        n = 1 << d
        row = levels[d]
        row[0] += 1
        if (x > y+1 or y > z+1 or 4*z > 3*n or x+z > n or
                y+z-x > n+1 or 2*z-y > n+1 or x+y > z+1):
            row[1] += 1
            continue
        m = masks[d]
        bits = (m[2*x+1] & m[2*y+1] & m[2*z+1] & m[2*(x-y)]
                & m[2*(x-z)] & m[2*(y-z)])
        if bits:
            row[2] += 1
            witness[(bits & -bits).bit_length()] += 1
        else:
            row[3] += 1
            for i,j,k in children:
                nodes.append((d+1,2*x+i,2*y+j,2*z+k))

    def certificate(name):
        with (ROOT/name).open(newline="",encoding="ascii") as fh:
            return [tuple(map(int,row.values())) for row in csv.DictReader(fh)]

    levels.extend([[0,0,0,0] for _ in range(4)])
    assert certificate(f"cover-{limit}.csv") == [(d,*r) for d,r in enumerate(levels)]
    assert certificate(f"multipliers-{limit}.csv") == list(enumerate(witness[1:],1))
    assert levels[14] == ([16,0,16,0] if limit == 1600000 else [0,0,0,0])
    assert sum(r[2] for r in levels) == sum(witness)
    print("Dyadic boxes",sum(r[0] for r in levels),"certified",sum(witness))


if __name__ == "__main__":
    for limit in (1600000, 1700000):
        print("Proposed table at", limit)
        check_cover(limit)
    print("Both subdivisions reproduced. Lifting thresholds unproved.")
