"""Exact arithmetic and local series checks for rank.md, using standard Python."""
from fractions import Fraction
from math import comb, factorial


def fixed_limit(d):
    return (sum(Fraction((-1)**(i-1), 2*factorial(i)) for i in range(1, d))
            + Fraction(1, factorial(d)))


def constants():
    assert fixed_limit(5) == Fraction(77, 240)
    # Use the odd alternating-series truncation at eleven as an upper bound.
    upper = sum(Fraction((-1)**(i-1), 2*factorial(i)) for i in range(1, 12))
    assert fixed_limit(5) > upper and fixed_limit(11) > upper
    leading = sum(Fraction((-1)**(i-1), 2*factorial(i)) for i in range(1, 6))
    assert leading == Fraction(19, 60)
    assert fixed_limit(5) - leading == Fraction(1, 240)
    for r in range(2000):
        assert r % 2 <= sum((-2)**(i-1)*comb(r, i) for i in range(1, 6))
    # The normalized positive error decreases with m. Check at m=7.
    coeff = sum(Fraction(i*14**i, 2*factorial(i)*7**5) for i in range(2, 6))
    assert coeff == Fraction(310, 343) < 1
    sizes = [2**i*factorial(5)//factorial(5-i) for i in range(1, 5)]
    for a, b, expected in [(2, 2, Fraction(5081, 24)), (1, 3, Fraction(15161, 48))]:
        assert sum(Fraction(a+b*n, 2*factorial(i)) for i, n in enumerate(sizes, 1)) == expected
    assert Fraction(7**5, 15) > 212+317
    print("Rank constants and first 2,000 parity inequalities verified")


def local_series(d, length):
    """Return h(1+w) in F_2[w]/(w^length), encoded by bits in ascending order."""
    mask = (1 << length)-1
    # B_0=0, B_1=1, B_j=B_{j-1}+(1+w)B_{j-2}.
    prev, current = 0, 1
    for _ in range(2, d+1):
        prev, current = current, (current ^ prev ^ (prev << 1)) & mask
    # Divide by (1+w)^d using d successive prefix sums modulo two.
    for _ in range(d):
        term = current
        for j in range(1, length):
            current ^= (term << j) & mask
    return {j for j in range(length) if current & (1 << j)}


def inverse_runs():
    for n in [19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71]:
        modulus = (1 << n)-1
        runs = {((1 << t)-1)*(1 << s) % modulus
                for s in range(n) for t in range(1, n)}
        for d in (-5, 23):
            assert d % modulus not in runs and pow(d, -1, modulus) not in runs
    print("Direct and inverse run exclusions verified at primes 19 through 71")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    constants()
    inverse_runs()
    assert local_series(11, 6) == {0, 5}
    assert local_series(23, 10) == {0, 8, 9}
    print("Local expansions at Y=1 verified for D=11 and D=23")
