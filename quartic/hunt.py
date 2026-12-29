"""Check order-four families through prime dimension 43.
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
    limit = {37: 9, 41: 5, 43: 3}.get(n, 15)
    size = 3 if n >= 37 else 7
    def parameters():
        for u in range(1, limit+1, 2):
            m, y = 1 << u, 1 << (u*pow(4, -1, n) % n)
            # Planes and tied lines in the K coordinates.
            for v in range(-size, size+1, 2):
                for r in range(-size, size+1, 2):
                    yield v+r*y, y
                for t in range(-size, size+1):
                    yield v-y+t*y**3, y
                yield v+y**3, y
            for j in range(-size, size+1):
                yield 1-y+y*y+j*y**3, y
            for h in range(1,u+1):
                if u % h == 0:
                    v = (m*(1<<h)-1)//(2**h-1)
                    yield v-y, y
    for den,y in parameters():
        total += 1
        if gcd(den,mod) != 1:
            skipped += 1
            continue
        d = (den+y-y*y)*pow(den,-1,mod) % mod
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
