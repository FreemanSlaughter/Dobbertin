"""Check the exceptional derivative family through prime dimension 43.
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
    # T = 2^h, m = 2^u and (A+1)/T = A+m.
    # Reduce the fraction before testing the denominator.
    if n <= 31:
        triples = ((u,h,j) for u in range(1,10) for h in range(1,9)
                   for j in range(1,n))
    else:
        triples = ((u,h,u*pow(order,-1,n) % n) for order in range(5,14)
                   for u in range(1,6) if gcd(u,order) == 1
                   for h in range(1,5))
    for u,h,j in triples:
        m,t,y = 1<<u,1<<h,1<<j
        a,b = 1-m*t,t-1
        g = gcd(a,b)
        a,b = a//g,b//g
        assert (a+b) == t*(a+m*b) and (a+b) % (2*t) == t
        total += 1
        den = a+b*y
        if gcd(den,mod) != 1:
            skipped += 1
            continue
        d = (a+b*y*y)*pow(den,-1,mod) % mod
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
