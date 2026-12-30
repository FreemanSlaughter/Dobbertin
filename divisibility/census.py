"""Compare exact high-divisibility survivors with six explicit sets.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
from math import gcd
import subprocess
import sys


def check(n, binary):
    m = (1 << n) - 1
    k = n // 2

    def rot(x):
        return min((x << j) % m for j in range(n))

    def orbit(x):
        return min(rot(x), rot(pow(x, -1, m)))

    def ratio(x, y):
        return orbit(x * pow(y, -1, m) % m)

    r = 1 << pow(4, -1, n)
    gold = [(1 << j) + 1 for j in range(k + 1)]
    ratios = {ratio(a, b) for a in gold for b in gold}
    five = {
        orbit((1 << k) + 3),
        orbit(1 + r - r*r),
        ratio(13, 3),
        orbit(1 + (3 << (k - 1))),
        orbit(1 + r*r - r**3)
    }
    survivors = set()
    for line in subprocess.check_output([binary, str(n)], text=True).splitlines():
        n0, d, b = map(int, line.split())
        assert n0 == n and orbit(d) == d and rot(pow(d, -1, m)) == b
        assert d not in survivors
        survivors.add(d)
    if n >= 19:
        assert len(ratios) == k*(k + 1)//2
        assert len(five) == 5 and not ratios & five
        assert survivors == ratios | five, (n, survivors ^ (ratios | five))
        print(n, len(ratios), len(survivors), flush=True)
    else:
        # Verify every survivor directly, using a primitive field polynomial.
        table, logs = field(n)
        def apn(d):
            powers = [0] + [table[(j*d) % m] for j in logs[1:]]
            return len({powers[i] ^ powers[i + 1] for i in range(0, m, 2)}) == (1 << (n - 1))
        standard = {orbit((1 << k) + 3), orbit(1 + r - r*r)}
        for i in range(1, k+1):
            if gcd(i, n) == 1:
                standard.update((orbit(1 + (1 << i)), orbit(1 - (1 << i) + (1 << (2*i)))))
        good = {d for d in survivors if apn(d)}
        assert good <= standard
        assert (ratio(13, 3) in good) == (n in (5, 7))
        print(n, len(survivors), sorted(good), flush=True)


def field(n):
    m = (1 << n) - 1
    for f in range(m + 2, 2 * m + 1, 2):
        powers, logs = [], [-1]*(m + 1)
        x = 1
        while logs[x] == -1:
            logs[x] = len(powers)
            powers.append(x)
            x <<= 1
            if x > m:
                x ^= f
        if len(powers) == m:
            assert x == 1 and logs[0] == -1
            return powers, logs
    raise AssertionError("No primitive polynomial found")


if __name__ == "__main__":
    for degree in range(5, 40, 2):
        check(degree, Path(sys.argv[1]).resolve())
