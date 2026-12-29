"""Truncated series proof for the k=2 exception in Theorem 1.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
if not __debug__:
    raise SystemExit("Enable assertions.")

# Powers of X modulo X^13 + X^4 + X^3 + X + 1.
ORDER = 8191
EXP = [1]
for _ in range(ORDER):
    value = EXP[-1] << 1
    EXP.append(value if value <= ORDER else value ^ 0x201B)
assert EXP.pop() == 1 and set(EXP) == set(range(1, ORDER+1))
LOG = {x: i for i, x in enumerate(EXP)}


def mul(a, b):
    return EXP[(LOG[a]+LOG[b]) % ORDER] if a and b else 0


def inv(a):
    return EXP[-LOG[a] % ORDER]


def fraction(index):
    t = EXP[index % ORDER]
    return mul(t, inv(1 ^ t))


N = 10
ONE = [1] + [0]*(N-1)
V = [1, 1] + [0]*(N-2)  # 1+v


def product(a, b):
    z = [0]*N
    for i, x in enumerate(a):
        for j, y in enumerate(b[:N-i]):
            z[i+j] ^= mul(x, y)
    return z


def power(unit, n):
    assert unit[0] == 1
    n %= 16  # Every principal unit has sixteenth power one modulo v^10.
    z = ONE
    while n:
        if n & 1:
            z = product(z, unit)
        unit = product(unit, unit)
        n >>= 1
    return z


def affine(x, unit):
    """Return 1 + x*(unit-1)."""
    assert unit[0] == 1
    return [1] + [mul(x, t) for t in unit[1:]]


def orders(f, g):
    """Eliminate by lowest term, closing the span under both generators."""
    basis = {}
    pending = [ONE]
    while pending:
        row = pending.pop()
        while any(row):
            j = next(i for i, x in enumerate(row) if x)
            if j not in basis:
                basis[j] = row
                pending.extend([product(row, f), product(row, g)])
                break
            previous = basis[j]
            c = mul(row[j], inv(previous[j]))
            row = [x ^ mul(c, y) for x, y in zip(row, previous)]
    return sorted(basis)


def check(m):
    # k=2, alpha=-2, z_*=-1, gamma=-1-2m. T denotes T(v)/T(0).
    E, C, B = fraction(1), fraction(2), fraction(-1)
    T = ONE

    def row(x, a, b):
        """H(a,b) divided by its central value."""
        numerator = affine(x, product(power(T, a), power(V, b)))
        return product(numerator, product(power(affine(E, T), -a), power(D, -b)))

    for _ in range(N):
        D = product(affine(C, product(power(T, 2), V)), power(affine(E, T), -2))
        error = row(B, -1, -1-2*m)
        error[0] ^= 1
        if not any(error):
            break
        # Correct the implicit equation by the inverse of its central derivative.
        T = [x ^ mul(inv(B ^ E), y) for x, y in zip(T, error)]
    assert not any(error)
    f, g = row(C, 2, 3), row(E, 1, 2)
    f[0] ^= 1
    g[0] ^= 1
    basis = orders(f, g)
    print("m mod 8 =", m % 8, "orders", basis, "dimension", len(basis))
    assert len(basis) >= 6


if __name__ == "__main__":
    for m in (2, 4, 8):
        check(m)
