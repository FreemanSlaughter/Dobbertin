"""Audit the interval manifest, positions of the pending entries and counts.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import re
import sys
from math import gcd
from pathlib import Path
from coverage import BASE, H, K, M, R

HERE = Path(__file__).resolve().parent
STEP = 16384


def main():
    if not __debug__:
        raise ValueError('Enable Python assertions')
    intervals = (HERE/'intervals.txt').read_text().splitlines()
    rows = K+1
    assert len(intervals) == (rows+STEP-1)//STEP == 123
    for i,line in enumerate(intervals):
        lo,hi,digest = line.split()
        assert (int(lo),int(hi)) == (i*STEP,min((i+1)*STEP,rows))
        assert re.fullmatch('[0-9a-f]{64}',digest)

    def read(name):
        return list(map(int,(HERE/name).read_text().splitlines()))
    pending = read('unresolved.txt')
    selected = {d%H for d in pending}
    row = {}
    e = 1
    for k in range(rows):
        if e in selected:
            row[e] = k
        e = e*BASE % H
    assert row.keys() == selected
    positions = [(row[d%H], d%R) for d in pending]
    assert all(0 < d < M and gcd(d,M) == 1 for d in pending)
    assert positions == sorted(set(positions))
    for k in (0,K):
        assert [s for r,s in positions if r==k] == list(range(1,R))

    if len(sys.argv) == 3:
        first,last = map(int,sys.argv[1:])
        assert 0 <= first <= last < len(intervals)
        for (k,_),d in zip(positions,pending):
            if first <= k//STEP <= last:
                print(d)
        return
    assert len(sys.argv) == 1
    direct = [int(line.split(',')[0]) for line in (HERE/'collisions.csv').read_text().splitlines()]
    survivors = read('survivors.txt')
    kept = set(survivors)
    assert [d for d in pending if d in kept] == survivors
    assert [d for d in pending if d not in kept] == direct
    total = rows*(R-1)
    print('normalized entries',total)
    print('distinct classes',total-(R-3))
    print('subgroup records',total-len(pending))
    print('separate checks',len(pending))
    print('direct collisions',len(direct))
    print('standard entries',len(kept))
    print('endpoint collisions',sum(d%H in (1,H-1) for d in direct))


if __name__ == '__main__':
    main()
