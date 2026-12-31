"""Check the 42 polynomials in the appendix to eleven.tex.

Independent of the survey, using only the Python standard library. Lists
store coefficients in ascending degree. F_128 = F_2[z]/(z^7 + z + 1).
"""
from functools import reduce
from operator import xor
from math import comb

if not __debug__:
    raise SystemExit('Run without -O')

# For each length, the first array gives the irreducible example and
# the second gives a simple rational root example. Index by twist mod 7.
CASES = {
    2: ([30, 30, 12, 28, 24, 26, 4], [4, 4, 8, 4, 4, 4, 6]),
    3: ([41, 22, 39, 14, 4, 30, 6], [2, 6, 2, 2, 2, 3, 2]),
    4: ([4, 6, 3, 3, 24, 6, 20], [2, 2, 2, 2, 4, 2, 3]),
}


def multiply(x, y):
    z = 0
    while y:
        if y & 1:
            z ^= x
        x <<= 1
        if x >= 128:
            x ^= 0x83
        y >>= 1
    return z


def power(x, d):
    y = 1
    for _ in range(d):
        y = multiply(x, y)
    return y


def inverse(x):
    assert x
    return power(x, 126)


def g(x):
    return power(x ^ 1, 11)


def h(x):
    return g(x) ^ power(x, 11)


def link(x, y):
    assert h(x)
    inv = inverse(h(y))
    return multiply(h(x), inv), multiply(g(x) ^ g(y), inv)


def coefficient(a, b, i):
    if comb(11, i) % 2 == 0:
        return 0
    return multiply(power(a, i), power(b, 11-i))


def row(c, a, b, i):
    """Coefficient of X^i in F_c(aX+b)."""
    return (multiply(c, coefficient(a, b, i)) ^
            multiply(c ^ 1, coefficient(a, b ^ 1, i)))


def polynomial(ell, j, z):
    x, y = 2, z if ell == 2 else 4
    c, d = power(x, 1 << j), power(y, 1 << j)
    for v in {2: [], 3: [z], 4: [2, z]}[ell]:
        a, b = link(x, y)
        x, y = v, multiply(a, v) ^ b
    a, b = link(x, y)
    f = [row(c, 1, 0, i) ^ row(d, a, b, i) for i in range(12)]
    return [multiply(k, inverse(f[-1])) for k in f]


def square_mod(w, f):
    v = [0]*21
    for i, a in enumerate(w):
        v[2*i] = multiply(a, a)
    for i in range(20, 10, -1):
        for j, a in enumerate(f):
            v[i-11+j] ^= multiply(v[i], a)
    return v[:11]


def evaluate(f, x):
    return reduce(xor, (multiply(a, power(x, i)) for i, a in enumerate(f)))


def verify():
    assert set(power(2, k) for k in range(127)) == set(range(1, 128))
    for x, y, u, v in [(2, 4, 16, 48), (16, 48, 2, 4)]:
        a, b = link(x, y)
        assert multiply(a, u) ^ b == v
    X = [0, 1] + [0]*9
    for ell, (irred, simple) in CASES.items():
        for j in range(7):
            f = polynomial(ell, j, irred[j])
            # Every irreducible factor then has degree dividing 11.
            w = X
            for _ in range(7*11):
                w = square_mod(w, f)
            assert w == X and all(evaluate(f, x) for x in range(128))
            g = polynomial(ell, j, simple[j])
            derivative = [a if i % 2 else 0 for i, a in enumerate(g) if i]
            assert any(not evaluate(g, x) and evaluate(derivative, x)
                       for x in range(128))
    print('Verified the two-link return and all 21 irreducible / simple-root pairs.')


if __name__ == '__main__':
    verify()
