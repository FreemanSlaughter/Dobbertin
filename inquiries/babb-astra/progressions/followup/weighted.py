"""Lower bounds on all weighted-degree tests of the remaining progressions."""
from functools import cache
from math import gcd
from pathlib import Path
import csv

if not __debug__:
    raise SystemExit("Enable assertions.")

K = 64
R = 1 << K


@cache
def powers(e):
    # Lower and upper numerators for R * 2^(j/e) for 0 <= j <= e.
    lo, hi = R, 2*R+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**e <= 2*R**e:
            lo = mid
        else:
            hi = mid
    assert lo**e <= 2*R**e < hi**e
    lower, upper = [R], [R]
    for _ in range(e):
        lower.append(lower[-1]*lo//R)
        upper.append((upper[-1]*hi+R-1)//R)
    assert lower[e] <= 2*R <= upper[e]
    lower[e] = upper[e] = 2*R
    # h_e is a Gaussian binomial at 2^(1/e). Round each factor outward.
    h0, h1 = R, R
    for i in range(1,e+1):
        assert lower[i] > R
        h0 = h0*(2*lower[i-1]-R)//(upper[i]-R)
        h1 = (h1*(2*upper[i-1]-R)+lower[i]-R-1)//(lower[i]-R)
    assert R <= h0 <= h1
    return (lower,h0), (upper,h1)


def bits(n, e, U):
    # C_e^2 = h_e^2/2^(e-1). The denominator also includes R^(4e+2).
    results = []
    for z,h in powers(e):
        D = sum(z[a%e] << (a//e) for a in U[1:])
        numerator = h*h*D**(4*e)
        results.append(numerator.bit_length()-1 - K*(2+4*e) - (e-1) - n)
    assert results[0] <= results[1]
    return results


def run():
    filename = Path(__file__).resolve().parents[1] / "campaign" / "input.csv"
    with filename.open() as f:
        rows = [(int(r['n']), int(r['t'])) for r in csv.DictReader(f)]
    count = tested = 0
    best = {}
    for n,t in rows:
        assert gcd(n,t) == 1
        for e in range(1,n):
            if gcd(e,n)>1:
                continue
            for origin in range(4):
                U = sorted((j-origin)*e*t%n for j in range(4))
                assert len(set(U))==4
                if gcd(e,*U)>1:
                    continue
                count += 1
                # C_e >= 1, D_U >= 2^(s/e). Only compute near the limit.
                if 4*U[-1] >= n+6:
                    continue
                tested += 1
                a,b = bits(n,e,U)
                assert a >= 4, (n,t,e,U,a,b)
                if a<6:
                    assert b==a
                    print(n,t,e,U,a)
                    best[n,t] = min(a,best.get((n,t),6))
    print(len(rows),"pairs,",count,"primitive presentations,",tested,"enclosures.")
    print("Within six bits:",best)


if __name__ == "__main__":
    run()
