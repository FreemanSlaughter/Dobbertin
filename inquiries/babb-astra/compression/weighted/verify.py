"""Check both continuous covers, both prime-grid lists, and the mixed volumes."""
import os
import subprocess
import sys
from functools import cache
from fractions import Fraction as F
from math import comb, gcd, isqrt
from pathlib import Path

from sparse import certificates, positions

ROOT = Path(__file__).resolve().parent
BUILD = ROOT/"build"
sys.path.insert(0, str(ROOT.parents[1]))
from progressions.followup.weighted import bits

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

BANDS = [(2600,), (2200, 2600), (2100, 2200), (2000, 2100)]


def constants():
    # Prove log_2 C_h^2 < 4.115 h by the same midpoint bound as for lifts.
    lower = sum(F(1, j*2**j) for j in range(1, 21))
    assert lower > F(693, 1000)
    partial = sum(F(2**j-1, j*j*3**j) for j in range(1, 29))
    tail = 3*F(2, 3)**29/29**2
    assert 3**200 < 2**317
    assert F(217,100) + 2*(partial+tail)/lower**2 < F(4115,1000)
    step = 281451161362437
    assert (step-1)**8192 < 1 << (48*8192-1) <= step**8192
    # The integer band is too narrow for two grid points in one coordinate.
    assert 2600 < 2**12
    # The rational obstructions survive the weighted test.
    for m, support in ((98, (0,1,20,32)), (89, (0,1,7,40))):
        widths = []
        for h in range(1, m):
            v = sorted(x*h % m for x in support)
            widths.append(m-max(y-x for x, y in zip(v, v[1:]+[m])))
        assert 4*min(widths) >= m
        print("Necessary divisor", m, "least other span", min(widths))


@cache
def prime(n):
    return n >= 2 and all(n%i for i in range(2, isqrt(n)+1))


@cache
def full_weighted(n, a, b, c):
    """Try all primitive weighted tests in this orientation."""
    # By AM-GM, C_h >= binom(2h-1,h). For h>n/10 even D_U>=3 suffices.
    stop = n//10 + 1
    assert comb(2*stop-1,stop)**2*3**(4*stop) >= 1 << n
    for h in range(1,stop):
        if any(n <= 4*(x*h % n) <= 3*n for x in (a,b,c)):
            continue
        U = positions(n, a, b, c, h)
        if 4*U[-1] >= n or gcd(h,*U) != 1:
            continue
        lo, hi = bits(n, h, (0, *U))
        if hi < 0:
            return True
        assert lo >= 0, (n, a, b, c, h, U, lo, hi)
    return False


def cover(name):
    exe = BUILD/name
    subprocess.run(["g++", "-O3", "-std=c++17", "-Wall", "-Wextra",
                    str(ROOT/(name+".cpp")), "-o", str(exe)], check=True,
                   env=dict(os.environ, TMPDIR=str(BUILD)))
    pending = set()
    for interval in BANDS:
        cmd = [str(exe), *map(str, interval)]
        lines = subprocess.check_output(cmd, text=True).splitlines()
        if len(interval) == 1:
            assert not lines
            continue
        low, high = interval
        for row in lines:
            n, a, b, c, sign = map(int, row.split())
            assert low <= n < high and prime(n) and sign in (1,2,3)
            assert 0 < a < b < c < n and max(a,b-a,c-b) <= n-c
            if sign & 1:
                pending.add((n,a,b,c))
            if sign & 2:
                pending.add((n,c-b,c-a,c))
    residual = sorted((s for s in pending if not full_weighted(*s)), reverse=True)
    print(name, len(pending), "candidates and", len(residual), "residuals", flush=True)
    return residual


def main():
    BUILD.mkdir(exist_ok=True)
    constants()
    first = cover("positions")
    second = cover("gaps")
    assert first == second and first[0][0] == 2351
    assert first == certificates()
    print("Both orientations covered for every prime from 2003.")


if __name__ == "__main__":
    main()
