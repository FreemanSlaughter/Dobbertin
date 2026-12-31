"""Produce exact dyadic thresholds and check the universal circle cover."""
from functools import cache
from pathlib import Path
import csv
import io
import subprocess
import sys

from exact import possible, test

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

ROOT = Path(__file__).resolve().parent
D = 1 << 25
CASES = [(5100, 5100, 470), (12769, 113, 250), (13000, 109, 450), (23000, 107, 450), (50000, 101, 450), (125000, 97, 98)]


def upper(a, b):
    # Smallest integer strictly greater than 2000 * log2(a/b).
    u = (a**2000 // b**2000).bit_length()
    assert a**2000 < b**2000 << u
    return u


@cache
def coefficients():
    values = [*range(4, 71), *range(72, 205, 4), *range(210, 501, 10),
              550, 650, 800, 1000, 1500, 2000, 3000, 5000, 8000]
    return [(upper(3*k*k, k-2), upper(4*k*k, (k-1)**2)) for k in values]


def prime(n):
    return n >= 2 and all(n % i for i in range(2, n))


def limits(n, p, cap):
    assert 0 < cap < n
    avoid = [q for q in range(p, cap+1) if prime(q)]
    for h in range(1, cap+1):
        best = max((1000*n - h*a)*D // (n*l) for a, l in coefficients())
        yield max(0, best) if all(h % q for q in avoid) else 0


BAND = (4500, 4500, 560)


def parameters():
    for case in CASES:
        yield (*case, *limits(*case))


def grid_input():
    start, p, cap = BAND
    degrees = [n for n in range(start, CASES[0][0]) if prime(n)]
    assert len(degrees) == 71 and min(degrees) > cap
    yield (start, p, cap, len(degrees))
    for n in degrees:
        # Maximum allowed integer width at each multiplier.
        yield (n, *(max((1000*n-1-h*a)//l for a,l in coefficients()) for h in range(1,cap+1)))
    yield tuple(limits(*BAND))


def check(rows, write=False):
    test()
    candidates = set(rows)
    assert candidates
    for n, a, b, c in candidates:
        assert 4500 <= n < 5100 and prime(n) and 0 < a < b < c < n
        assert a <= c-b and max(a,b-a,c-b) <= n-c
    residual = sorted(row for row in candidates if possible(*row))
    print(f"{len(candidates)} candidates, {len(residual)} residual triples, "
          f"{len(set(r[0] for r in residual))} degrees, largest {residual[-1][0]}")
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["n", "a", "b", "c"])
    writer.writerows(residual)
    data = out.getvalue().encode("ascii")
    path = ROOT / "remaining.csv"
    if write:
        path.write_bytes(data)
    assert path.read_bytes() == data
    assert len(residual) == 244 and residual[-1][0] == 4817


def obstructions():
    # For an arc strictly shorter than 1/4, lift about the point at 0.
    for n,a,b,expected in [
            (89,7,40,[(2,14,-9),(11,-12,-5),(13,2,-14)]),
            (98,20,32,[(6,22,-4),(9,-16,-6),(15,6,-10),
                       (19,-12,20),(24,-10,-16)])]:
        inside = []
        widths = []
        for h in range(1,n):
            r = sorted({h*u%n for u in (0,1,a,b)})
            widths.append(n-max(y-x for x,y in zip(r,r[1:]+[n])))
            vals = tuple((h*u+n//2)%n-n//2 for u in (1,a,b))
            if vals[0]>0 and 4*max(map(abs,vals))<n:
                inside.append(vals)
        assert inside == expected
        assert min(widths) == n//4+1
        print(f"Grid of order {n}: minimum width {min(widths)}/{n}.")


def run(write):
    obstructions()
    jobs = [(*row[:3], 0, *row[3:]) for row in parameters()]
    source = "".join(" ".join(map(str, row))+"\n" for row in jobs+list(grid_input()))
    result = subprocess.run([ROOT / "build/circle"], text=True, input=source,
                            check=True, stdout=subprocess.PIPE)
    candidates = []
    summaries = []
    for line in result.stdout.splitlines():
        if line.startswith("candidate "):
            candidates.append(tuple(map(int,line.split()[1:])))
        else:
            print(line)
            summaries.append(tuple(map(int,line.split()[:3])))
    assert summaries == [(n,p,0) for n,p,_ in CASES]+[(4500,4500,71)]
    check(candidates, write)


if __name__ == "__main__":
    if sys.argv[1:] == ["--limits"]:
        for row in parameters():
            print(*row)
    elif sys.argv[1:] == ["--band"]:
        print(*BAND, *limits(*BAND))
    elif sys.argv[1:] == ["--check-band"]:
        check(tuple(map(int, line.split())) for line in sys.stdin)
    elif sys.argv[1:] in ([], ["--write"]):
        run("--write" in sys.argv)
    else:
        raise SystemExit("See README.md for verification commands.")
