"""Short exact certificate for the uniform cutoff. Run with Python 3.10+."""
from fractions import Fraction
from itertools import product
from math import gcd

from flags import bound, step

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

N = 27
M = [step((1, -1, 0), i) for i in (0, 1)]
alpha = Fraction(86, 11)


def apply(bit, vector):
    return [sum(c*vector[j] for j, c in row) for row in M[bit]]


def action(word, vector):
    for bit in reversed(word):
        vector = apply(bit, vector)
    return vector


def cost(word):
    return 15**len(word)*16**sum(word)


def transfer_check():
    assert all(c > 0 for mat in M for row in mat for j, c in row)
    v = [1]*N
    for _ in range(7):
        v = [32*a+b for a, b in zip(apply(0, v), apply(1, v))]
    assert min(v) > 0
    four = list(product(range(2), repeat=4))
    initial = {w: action(w, v) for w in four}
    assert all(min(y) > 0 for y in initial.values())
    for w in four:
        for bit in (0, 1):
            assert all(a <= cost((bit,))*b
                       for a, b in zip(action(w+(bit,), v), initial[w]))

    # Replace the last basis vector by a multiple of v, after four
    # preceding matrices. Accumulate the resulting diagonal bound.
    basis = [[int(i == j) for i in range(N)] for j in range(N)]
    worst = Fraction(0)
    for w in four:
        for bit in (0, 1):
            factors = [max(Fraction(a, b) for a, b in
                           zip(action(w+(bit,), e), initial[w])) for e in basis]
            for u in four:
                trace = sum(a*b for a, b in zip(factors, initial[u]))
                worst = max(worst, trace / (cost(u)*cost((bit,))))
    assert worst <= Fraction(199, 200)
    print("All 512 diagonal tests passed. Maximum at most 199/200.")
    assert 2*Fraction(4, 15)**5 < Fraction(1, 200)
    for ell in (2, 3, 4):
        for s in range(ell+1):
            assert bound(ell, s) <= 15**ell*16**s


def lattice_check():
    assert 15**22 < 2**86
    cutoff = 24*alpha*(alpha+8)/(alpha+12)
    assert cutoff < 150
    assert alpha > 4
    print("Minkowski threshold:", cutoff)
    hard = []
    tested = 0
    for n in range(128, 150):
        for t in range(1, n//2+1):
            if gcd(n, t) != 1:
                continue
            tested += 1
            for ell in range(1, n//7+1):
                s = min(ell*t % n, -ell*t % n)
                if max(86*ell + 88*s, 42*ell + 132*s) < 11*n:
                    break
            else:
                hard.append((n, t))
    exceptional = {(131, 40): (13, 4), (131, 47): (3, 10), (133, 61): (2, 11)}
    assert hard == list(exceptional)
    print("Unit steps up to sign in dimensions 128 through 149:", tested)
    for (n, t), (ell, s) in exceptional.items():
        assert 2 <= ell < n and gcd(ell, s) == 1 and s == min(ell*t % n, -ell*t % n)
        estimate = bound(ell, s)
        assert estimate >= 4 and (estimate - 4)**2 * (1 << n) < ((1 << n)-1)**2
        print(n, t, ell, s, estimate)


if __name__ == "__main__":
    transfer_check()
    lattice_check()
