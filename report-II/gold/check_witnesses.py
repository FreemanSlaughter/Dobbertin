"""Check every exceptional-exponent witness in witnesses.txt using ordinary Python."""
from pathlib import Path


def multiply(x, y, modulus):
    z = 0
    n = modulus.bit_length() - 1
    while y:
        if y & 1:
            z ^= x
        y >>= 1
        x <<= 1
        if x >> n:
            x ^= modulus
    return z


def power(x, d, modulus):
    z = 1
    while d:
        if d & 1:
            z = multiply(z, x, modulus)
        x = multiply(x, x, modulus)
        d >>= 1
    return z


def gcd(x, y):
    while y:
        while x.bit_length() >= y.bit_length():
            x ^= y << (x.bit_length() - y.bit_length())
        x, y = y, x
    return x


def irreducible(p):
    n = p.bit_length() - 1
    x = 2
    # If p is reducible, some irreducible divisor has degree i <= n/2.
    # That divisor divides X^(2^i)+X.
    for i in range(1, n // 2 + 1):
        x = multiply(x, x, p)
        if gcd(x ^ 2, p) != 1:
            return False
    return True


def verify(path):
    seen = []
    for row in path.read_text().splitlines():
        ell, p, x, y, z = map(int, row.split())
        seen.append(ell)
        h = 1 << ell
        m = 2 * ell + 1
        q = 1 << m
        r, rem = divmod(q + (-1)**(ell+1) * h - 1 - 3*(h+1), 6)
        assert rem == 0
        d = (h + 1 - r * (q - 1)) % (q*q - 1)
        assert d > 0 and p.bit_length() == 2*m+1 and irreducible(p)
        assert 0 <= x < q*q and 0 <= y < q*q and y not in (x, x ^ 1)
        for a in (x, y):
            assert power(a, d, p) ^ power(a ^ 1, d, p) == z
        print(f"Verified ell={ell}, m={m}, r={r}, d={d}")
    assert seen == list(range(2, 15))


if __name__ == "__main__":
    verify(Path(__file__).with_name("witnesses.txt"))
