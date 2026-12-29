"""Replay the cubic test on the main exceptions and additional cases.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from csv import reader
from pathlib import Path
from sys import argv

from cubic_test import decide, reduced
from extra import HERE, load, outside

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def standard_examples():
    # The two standard families occurring with irrational cubic formulas.
    count = 0
    for j in range(1,301):
        if j % 3 == 0:
            continue
        for sign in (1,-1):
            P, Q = [1,0,0], [1,0,0]
            P[j%3] += sign << (j//3)
            if sign == -1:
                P[(2*j)%3] += 1 << (2*j//3)
            for key in (reduced(P,Q),reduced(Q,P)):
                assert not decide(key)[0], (j,key)
                count += 1
    return count


def sample(keys):
    out = set()
    for key in keys:
        a,b,c,d = key
        assert reduced((a,b,c),(d,0,0)) == key
        inverse = reduced((d,0,0),(a,b,c))
        result = decide(key)[0]
        assert result == decide(inverse)[0]
        if not result:
            out.add(key)
    return out


def read(path):
    with Path(path).open(newline="") as f:
        return {tuple(map(int,row[:4])) for row in reader(f)}


if __name__ == "__main__":
    if len(argv) != 4:
        raise SystemExit("Run check_cli.py misses.csv residual.csv search-residual.csv")
    known = standard_examples()
    print(known, "standard orientations checked")
    keys = read(argv[1])
    assert len(keys) == 12938
    box = sample(keys)
    assert box == read(argv[2]) and len(box) == 2819
    print(len(keys)-len(box), "additional passes from the box")
    mod = load("certificate", HERE.parent/"cubic-search"/"check.py")
    more = sample(key for key,_,_ in outside(mod))
    assert more == read(argv[3]) and len(more) == 1605
    print(2879-len(more), "local passes from the additional search")
