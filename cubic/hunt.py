"""Check the scaled Kasami difference over binary fields of prime extension degree at most 43.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import csv
import lzma
import sys
from math import gcd
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "residuals"))
from verify import TAILS, field, known, make_batch
sys.path.insert(0, str(HERE.parent / "intervals"))
from verify_short import check

if not __debug__:
    raise SystemExit("Enable assertions.")


def targets(n):
    mod = (1 << n) - 1
    skipped = standard = nonunit = linear = total = 0
    previous = known(n)
    need = set()
    for b in range(1, 32, 2):
        for a in range(-31, 32, 2):
            if gcd(a,b) != 1 or a == b:
                continue
            steps = range(1, n) if n <= 31 else (1,2,4,5)
            for j in steps:
                if n > 31:
                    if ((a-b) & (b-a)) != 1 << j:
                        continue
                    j = j * pow(3, -1, n) % n
                total += 1
                if gcd(b, mod) > 1:
                    skipped += 1
                    continue
                y = 1 << j
                d = (1 + a*pow(b, -1, mod)*y*(y-1)) % mod
                if gcd(d, mod) > 1:
                    nonunit += 1
                elif d in previous:
                    standard += 1
                elif d == 1:
                    linear += 1
                else:
                    need.add(d)
    print(n,total,skipped,nonunit,standard,linear,
          total-skipped-nonunit-standard-linear,len(need),flush=True)
    return sorted(need)


def run(finder=None):
    records = []
    path = HERE / 'hunt.csv.xz'
    print("n total bad_denominator nonpermutation standard linear uses witnesses")
    if not finder:
        with lzma.open(path,"rt") as f:
            supplied = iter([tuple(map(int,r)) for r in csv.reader(f)])
    for n,t in TAILS.items():
        if n == 25:
            continue
        assert n >= 5 and all(n%i for i in range(2,n))
        jobs = targets(n)
        field(n,t)  # Validate the field polynomial.
        standards = {n: known(n)}
        if finder:
            supplied = iter(make_batch(n,t,jobs,finder,4))
        for d in jobs:
            a,b,x,y = next(supplied)
            assert (a,b) == (n,d)
            check(d,1,n,x,y,standards,TAILS)
            records.append((n,d,x,y))
    if finder:
        with lzma.open(path,"wt") as f:
            csv.writer(f,lineterminator="\n").writerows(records)
    assert next(supplied,None) is None
    print("Verified",len(records))


if __name__ == "__main__":
    run(*sys.argv[1:])
