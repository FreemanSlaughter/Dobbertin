"""Small arithmetic checks for the fourth-power row change, using only Python."""
from functools import lru_cache
from itertools import combinations, product
from math import gcd


def check_exception():
    def multiply(a, b):
        out = 0
        while b:
            if b & 1:
                out ^= a
            a <<= 1
            if a & 128:
                a ^= 0b10000011  # T^7+T+1
            b >>= 1
        return out

    def power(a, n):
        acc = 1
        while n:
            if n & 1:
                acc = multiply(acc, a)
            a = multiply(a, a)
            n >>= 1
        return acc

    assert {power(2, j) for j in range(127)} == set(range(1, 128))
    psi = pow(2, 2*pow(5, -1, 7), 127)
    numerator = (1 - psi**2 + psi**3) % 127
    denominator = (1 - psi + psi**3) % 127
    exponent = numerator*pow(denominator, -1, 127) % 127
    assert (psi, numerator, denominator, exponent) == (64, 112, 80, 103)
    assert gcd(exponent-1, 127) == 1
    for a in (28, 44):
        assert power(a, exponent) ^ power(a+1, exponent) == 25


def determinant(matrix):
    """Exact sparse determinant by expansion along a sparsest row."""
    if not matrix:
        return 1
    i = min(range(len(matrix)), key=lambda j: sum(bool(x) for x in matrix[j]))
    rows = matrix[:i] + matrix[i+1:]
    return sum((-1)**(i+j) * x *
               determinant([r[:j]+r[j+1:] for r in rows])
               for j, x in enumerate(matrix[i]) if x)


def minor_violation(f):
    """Try all short-run sets at small orders and selected other orders."""
    n = len(f)
    t = next(j for j in range(2, n) if f[j])
    # Solve nu * f = 1-psi in F2[psi]/(psi^n).
    nu = [1]
    for j in range(1, n):
        nu.append(((j == 1) + sum(f[j-k]*nu[k] for k in range(j))) % 2)

    @lru_cache(maxsize=None)
    def row(i, j):
        # L_i = psi^(i+1) + f*(psi^i + ... + psi^(j-1)).
        r = [int(i+1 == h) for h in range(n)]
        for u in range(i, j):
            for h, coeff in enumerate(f):
                carry, col = divmod(u+h, n)
                r[col] += (4**carry) * coeff
        return r

    def violates(order):
        assert sorted(order) == list(range(n))
        changed = {}
        for i in range(n-1):
            j = next(k for k in order if i == k or (k > i and nu[k-i-1]))
            if i != j:
                changed[i] = row(i, j)
        return abs(determinant([[r[j+1] for j in changed]
                                for r in changed.values()])) > 1

    for size in range(2, n):
        for indices in combinations(range(n-1), size):
            if any(b-a == t for a, b in zip(indices, indices[t:])):
                continue
            order = list(range(n))
            for i in indices:
                if i-1 in indices:
                    continue
                j = i+1
                while j in indices:
                    j += 1
                order[i:j+1] = order[i:j+1][::-1]
            if violates(order):
                return True

    for p in range(3, n-1):
        tail = list(range(p+2, n))
        for center in (list(range(1, p+1)), [2, 1, *range(3, p+1)],
                       list(range(p, 0, -1))):
            if violates([p+1, *center, 0, *tail]):
                return True
    return False


def verify_torsion():
    for n in range(5, 302, 2):
        h = 4*(n//4)
        assert h < n <= 2*h
        assert sorted(2*i % n for i in range(n)) == list(range(n))
        for m in range(-49, 50, 2):
            if abs(m) == 1:
                continue
            value = m**(h//2)-2
            assert value > 0 and value % 8 == 7 and value % 3
            assert (m**h-4) % value == 0
            assert gcd(value, m*(m-1)) == 1


def main():
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    check_exception()
    verify_torsion()
    print("Degree-seven collision and torsion arithmetic through order 301 passed.")
    for n in (5, 7, 9):
        count = 0
        for m in (-1, 1):
            for tail in product((-1, 0, 1), repeat=n-2):
                if not any(tail[1:]):
                    continue
                f = (m, -1, *tail)
                if f == (1, -1, 0, 1, 0):
                    continue
                assert minor_violation(f), f
                count += 1
        print("Order", n, "excluded", count, "coefficient vectors by minors.")


if __name__ == "__main__":
    main()
