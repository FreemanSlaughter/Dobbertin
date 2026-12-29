"""Extend the independent polygon cutoff to n > 113 using small subfields."""
from math import gcd
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from verify import field, records


def check():
    sub = {}
    for a, b, c, u, v in records("followup/subfields.csv", "n,t,tail,x,y"):
        h, step, tail = int(a), int(b), int(c)
        power = field(h, tail)
        x, y = int(u, 16), int(v, 16)
        assert 0 < step <= h//2 and 0 <= x < 1 << h and 0 <= y < 1 << h and x ^ y > 1
        d = sum(1 << (j*step % h) for j in range(4))
        assert power(x, d) ^ power(x ^ 1, d) == power(y, d) ^ power(y ^ 1, d)
        sub[h, step] = False
    tested = 0
    missed = []
    for n in range(114, 128):
        for t in range(1, n//2+1):
            if gcd(n, t) > 1:
                continue
            tested += 1
            for ell in range(1, n//7+1):
                s = min(ell*t % n, -ell*t % n)
                if max(86*ell + 88*s, 42*ell + 132*s) < 11*n:
                    break
            else:
                missed.append((n, t))
    print(f"{tested} units up to sign, {len(missed)} misses")
    vertical = [tuple(map(int, row)) for row in
                records("followup/vertical.csv", "n,t,length,s,bound,minors")]
    for n, t in missed:
        if n % 3 == 0 or n % 4 == 0:
            h = 3 if n % 3 == 0 else 4
            print(n, t, "elementary", h)
        elif (n, t) == (127, 11):
            row, = [r for r in vertical if r[:2] == (n, t)]
            _, _, ell, s, value, _ = row
            assert (ell, s) == (12, 5) and min(ell*t % n, -ell*t % n) == s
            assert gcd(ell, s) == gcd(n, 3*ell*s) == 1 and 0 < value**2 < 1 << n
            print(n, t, "vertical", value)
        else:
            pair, = [(h, step) for h, step in sub
                     if n % h == 0 and min(t % h, -t % h) == step]
            sub[pair] = True
            print(n, t, "subfield", *pair)
    assert all(sub.values()) and missed[-1] == (127, 11)


if __name__ == "__main__":
    check()
