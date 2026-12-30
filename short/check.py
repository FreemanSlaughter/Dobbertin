"""Coverage of the short return theorem in the two residual samples.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
from pathlib import Path
from math import inf
from csv import reader
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "residuals"))
from sample import reduced, cases


def two(v):
    return v & -v if v else inf


def short(a, b, c, d):
    assert a % 2 and d % 2 and (b or c)
    a -= d
    x, y, r = ((b*b-a*c)*d, (2*c*c-a*b)*d, (a*a-2*b*c)*d)
    w = r+a**3+2*b**3+4*c**3-6*a*b*c
    u, b, c = map(two,(a,b,c))
    odd = {z//two(z) for z in (x,y,r,w) if z}
    return bool(x and y and len(odd)>1 and u<min(2*b*c,2*b**3,4*c**3))


def check(rows):
    counts = Counter()
    seen = set()
    for key, label in rows:
        a,b,c,d = key
        inverse = reduced((d,0,0),(a,b,c))
        canonical = min(key,inverse)
        assert canonical not in seen
        seen.add(canonical)
        assert short(*key) == short(*inverse)
        if short(*key):
            counts[label] += 1
    print(len(seen), sorted(counts.items()), sum(counts.values()))
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    with open(sys.argv[1],newline='') as stream:
        first = check((tuple(map(int,row[:4])),row[-1]) for row in reader(stream))
    assert first == {"both bad":340, "zero V":138, "zero weight":125}
    second = check((reduced(p,q),label) for _,p,q,label,_ in cases())
    assert second == {"double":2632, "link":469, "zero":350}
