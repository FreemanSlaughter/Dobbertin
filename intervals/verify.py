"""Recheck prime dimensions and derivative witnesses, with Python integers only."""
import csv
import sys
from math import isqrt
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT.parent / "templates"))
from standard import Template

SQUARE = [sum(((b >> i) & 1) << (2*i) for i in range(8)).to_bytes(2, "little")
          for b in range(256)]


def verify(n, ell, m, tail, x, y):
    assert n > 5 and all(n % d for d in range(2, isqrt(n)+1))
    assert 2 <= ell < n and m >= 3 and m % 2
    mask = (1 << n) - 1
    assert 0 < tail < mask and tail % 2 and tail.bit_count() % 2 == 0
    shifts = [i for i in range(tail.bit_length()) if tail >> i & 1]

    def reduce(a):
        while a > mask:
            hi, a = a >> n, a & mask
            for i in shifts:
                a ^= hi << i
        return a

    def frob(a, steps):
        for _ in range(steps):
            bs = a.to_bytes((n+7)//8, "little")
            a = reduce(int.from_bytes(b"".join(map(SQUARE.__getitem__, bs)), "little"))
        return a

    def mul(a, b):
        z = 0
        while b:
            z ^= a << ((b & -b).bit_length()-1)
            b &= b-1
        return reduce(z)

    def power(a, k):
        z = 1
        for bit in bin(k)[2:]:
            z = mul(z, z)
            if bit == "1":
                z = mul(z, a)
        return z

    # A divisor of X^(2^n) + X with degree n and no linear factors
    # is irreducible here since n is prime.
    assert frob(2, n) == 2
    assert 2 <= x <= mask and 2 <= y <= mask and x ^ y > 1
    e = pow(ell, -1, n)

    def delta(a):
        b = a ^ 1
        A = frob(a, e)
        B = A ^ 1
        return mul(power(a, m), B) ^ mul(power(b, m), A), mul(A, B)

    f, g = delta(x)
    h, k = delta(y)
    assert g and k and f and mul(f, k) == mul(g, h)
    X = frob(x, e)
    assert mul(power(x, m-1), X ^ 1) != mul(power(x ^ 1, m-1), X)
    case = Template(ell, [m, -1], [1])
    assert case.j and not case.matches
    T = 96 + 336*ell + ((m+1)**(96*ell)-1).bit_length()
    K = (m+1)**(ell-1)*(m+2)
    assert T < n <= 4*T and 2*n >= K
    print(f"Verified n={n}, ell={ell}, m={m}, T={T}, K={K}, x={x}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Please enable assertions.")
    with (ROOT / "witnesses.csv").open() as f:
        for row in csv.reader(f):
            verify(*map(int, row[:4]), *[int(s, 16) for s in row[4:]])
