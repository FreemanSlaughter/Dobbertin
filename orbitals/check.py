"""Finite checks for the four-point and period arguments, Python 3.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def field(degree, tail):
    q = 1 << degree

    def mul(a, b):
        c = 0
        while b:
            if b & 1:
                c ^= a
            b >>= 1
            a <<= 1
            if a >= q:
                a ^= q | tail
        return c

    def power(a, n):
        z = 1
        while n:
            if n & 1:
                z = mul(z, a)
            n >>= 1
            a = mul(a, a)
        return z

    assert {power(2, j) for j in range(q-1)} == set(range(1, q))
    return power


def fifteen():
    power = field(4, 3)
    for a, b in product((0, 1, 2, 4, 8), repeat=2):
        if a == b:
            continue
        def four(e):
            return tuple(power(2, (e*k) % 15) for k in (0, -4, 5, -1))
        for row in (four(a), four(b)):
            x, y, z, w = row
            assert x ^ y ^ z ^ w == 0
            assert tuple(power(t, 4) for t in row) == (x, w, z, y)
        assert len(set(zip(four(a), four(b)))) == 4
        assert (4*(a-b)) % 15 and (6*(a-b)) % 15
    print("Checked all 20 ordered distinct rows of the F16 test.")


def lifts():
    # For P=5+T,Q=89 the row lattice is the full parameter lattice.
    power = field(11, 5)
    assert 2**11-1 == 23*89
    lam = pow(2, 6, 23)
    assert pow(lam, 2, 23) == 2 and (5+lam) % 23 == 0
    assert pow(lam, 11, 23) == 1 and lam != 1
    xi = power(2, 89)
    assert power(xi, 23) == 1 and xi != 1
    for i in (0, 1):
        zq = power(xi, 89*lam**i)
        w = power(1 ^ zq, 2046)
        assert power(w, 23) != 1
        assert power(power(w, 23), 89) == 1
        print("Row", i, "zQ", zq, "w", w, "w^23", power(w, 23))


def projective_lines(q):
    # For q prime, index the lines by (1,t) and (0,1).
    def chi(a):
        z = pow(a, (q-1)//2, q)
        return -1 if z == q-1 else z
    lines = [(1, t) for t in range(q)] + [(0, 1)]
    S = [[chi(x*v-y*u) for u, v in lines] for x, y in lines]
    assert S == list(map(list, zip(*S)))
    for i, row in enumerate(S):
        for j, col in enumerate(S):
            assert sum(x*y for x, y in zip(row, col)) == q*(i == j)
    # Count all nonsquare determinant matrices with multiplicity.
    counts = [0]*(q+2)
    for a, b, c, d in product(range(q), repeat=4):
        if chi(a*d-b*c) != -1:
            continue
        fixed = [((a*x+b*y) if x else (c*x+d*y)) % q
                 for x, y in lines if ((a*x+b*y)*y-(c*x+d*y)*x) % q == 0]
        counts[len(fixed)] += 1
        if len(fixed) == 2:
            assert chi(fixed[0])*chi(fixed[1]) == -1
    assert sum(counts) == 2*counts[0] == 2*counts[2]
    print("Prime", q, "abstract matrices fixing zero or two lines", counts[0], counts[2])


if __name__ == "__main__":
    fifteen()
    lifts()
    for q in (5, 13, 17):
        projective_lines(q)
