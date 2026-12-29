"""Check the case split on complete and residual samples.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import csv
import sys
from collections import Counter
from pathlib import Path
from classify import classify, inverse, locate, reduced, standard, normalize
import runpy
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "residuals"))
from sample import cases


def earlier():
    module = runpy.run_path(str(Path(__file__).resolve().parents[1] / "cubic-search" / "check.py"))
    for (j, *q), *_ in module["cases"]():
        p = q.copy()
        p[j % 3] += 1 << (j//3)
        yield reduced(p, q)


def rows(path):
    with open(path, newline="") as stream:
        for row in csv.reader(stream):
            yield tuple(map(int, row[:4]))


def check(name, expected, keys):
    counts = Counter()
    for key in keys:
        other = inverse(key)
        assert inverse(other) == key
        assert not standard(key) and not standard(other)
        stage = locate(key)
        assert stage == locate(other)
        counts[stage] += 1
    total = sum(counts.values())
    assert total == expected
    print(name, total)
    for stage in sorted(counts):
        print(f"  {stage:<14} {counts[stage]:7d}")


def controls():
    n = 0
    for ell in range(1, 301):
        if ell % 3 == 0:
            continue
        def power(j):
            return (1 << (j//3)) if j > 0 else 0
        b = power(ell) if ell%3 == 1 else 0
        c = power(ell) if ell%3 == 2 else 0
        for label, P in (("Gold", (1,b,c)), ("Kasami", (1,2*c*c-b,b*b-c))):
            k = reduced(P, (1,0,0))
            assert classify(k) == (label,ell,False)
            assert classify(inverse(k)) == (label,ell,True)
            assert locate(k) == ("zeros" if label == "Gold" else "equal")
            n += 2
    print("Standard controls", n)
    for a in range(-8, 9):
        for b in range(-8, 9):
            for c in range(-8, 9):
                if a or b or c:
                    v, p = normalize((a, b, c))
                    original = [0, 0, 0]
                    for i, t in enumerate(p):
                        original[(i+v) % 3] = t << ((i+v)//3)
                    assert original == [a, b, c]
    print("Normalization controls", 17**3-1)


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) != 4:
        raise SystemExit("Use python3 -B check.py box.csv resid.csv resid2.csv")
    controls()
    check("Original residual box", 2819, rows(sys.argv[2]))
    check("Earlier search residuals", 1605, rows(sys.argv[3]))
    check("Entire earlier search", 2879, earlier())
    check("Additional search", 16686, (reduced(p,q) for _,p,q,_,_ in cases()))
    check("Entire original box", 993908, rows(sys.argv[1]))
