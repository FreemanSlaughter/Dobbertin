"""Exact checks for the signed and prescribed-residue lift bounds."""
from fractions import Fraction as F
from math import gcd

from descent import primes
from subfield import power_test

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

N = 9_000_000
P = primes(89)
A = F("12.115")
B = F("4.115")


def levels():
    """Try every possible first exceptional level, including repeated factors."""
    levels = 0
    rmax = {p: 0 for p in P[1:]}
    for g in range(2, 99):
        if g == 97:
            continue
        r = g
        while r > 1:
            levels += 1
            p = next(p for p in P if r % p == 0)
            if p == 2:
                assert N > 14*r
            else:
                assert r == p or p < 11
                rmax[p] = max(r, rmax[p])
            r //= p
    assert levels == 231
    for p, r in rmax.items():
        assert r
        m = F(N, r)
        assert m > 63*p
        if p >= 23:
            assert m >= 1120*p
            continue
        assert m > 1300*p**2
        if p < 19:
            assert m > 97*p**3*(3 if p == 3 else 1)
        else:
            assert m > 69*p**3
        if p <= 13:
            assert m > 200*p**3
        else:
            for q in range(1, 5*p):
                # m=qM. The low indices are checked before any scaling.
                M = m/q
                assert M > 8*p
                if not q % p:
                    assert q % (p*p) and M > 8*p*p
                elif q > 1:
                    r = next(r for r in P if q % r == 0)
                    assert M > 8*p*min(5, r)
                    if r > 5:
                        assert 2*M > 5*p*r and M > 1000
                        assert F("28.01")/(2*M) + F("4.01")/min(p, r) < 1
    print(levels, "ordered levels. Maximum remaining indices at 3, 5, 7:",
          *(rmax[p] for p in (3, 5, 7)))


def grids():
    """Check the two projection regimes, including centered orientations."""
    power_test(F(3*1024**2, 1022)**2, F(24), strict=True)
    power_test(F(4*1024**2, 1023**2)**2, F("4.01"), strict=True)
    rows = 0
    for p in P:
        if p < 19:
            continue
        def center(x):
            return (x+p//2) % p - p//2
        for kind in ((1,) if p == 19 else (1, 2)):
            for beta in range(0 if kind == 2 else 1, p):
                size = p
                for x in range(1, p):
                    a, b = center(x), center(x*beta)
                    value = max(abs(a), abs(b)) if kind == 1 else max(0, a, b)-min(0, a, b)
                    size = min(size, value)
                R = F(size, p)
                assert R <= (F(4,19) if p == 19 else F(3+kind,23))
                d = 20 if p == 19 else 9
                budget = 1300*p if p == 19 else 1120
                assert p >= d or (p == 19 and kind == 1)
                # For p=19,d0=20, d=19 can have nontrivial p-part.
                extra = p if p == 19 else 1
                assert extra*A*(d-1)*5 < budget
                assert 8*(d-1)**2 < budget
                rate = F(5, 2*budget)
                assert rate*p < F(1, 5)
                if kind == 1:
                    span = R + F(1, 2*d) + F(1, 10*p)
                else:
                    span = max(R, R/2 + F(1, d) + F(1, 10*p)) + rate
                assert 24*rate + F("4.01")*span < 1
                rows += 1
    print(rows, "residue ratios and both interval estimates passed.")


def dyadic_up(x):
    """Ceiling of 2^x to 32 binary places, by exact integer comparisons."""
    assert x >= 0
    scale = 1 << 32
    lo, hi = 0, scale << (x.numerator//x.denominator + 1)
    target = 1 << (x.numerator + 32*x.denominator)
    while lo+1 < hi:
        mid = (lo+hi)//2
        if mid**x.denominator < target:
            lo = mid
        else:
            hi = mid
    assert (hi-1)**x.denominator < target <= hi**x.denominator
    return F(hi, scale)


def positive(a, b, cap):
    """Prove a*(4.115 + 4*log2(3+2^(b/a))) < cap."""
    upper = 3 + dyadic_up(F(b, a))
    power_test(upper, (F(cap, a) - B)/4, strict=True)


def signed():
    # Recover 4.115 from the series estimate of the weighted-lifts paper.
    L = F("0.69314")
    assert sum(F(1, (1 << j)*j) for j in range(1, 21)) > L
    assert 3**200 < 2**317
    S = sum(F((1 << j)-1, j*j*3**j) for j in range(1, 29))
    S += 3*F(2, 3)**29/29**2
    assert F(217, 100) + 2*S/L**2 < B
    assert 5*A/1300 + F(4, 5) < 1
    # For b >= 13, convexity reduces to b=13 and b=H/5.
    assert A/13 + F(52, 1300) < 1
    assert 4*A + 48 < 97
    direct = companion = 0
    for a in range(1, 5):
        for b in range(1, 13):
            if (a,b) == (4,12):
                # Divide out four prime to 19. Here ell=1.
                expected = 69*19**2//4
                assert 3*11**(4*19**2) < 2**(1 + expected)
            else:
                positive(a,b,69)
            direct += 1
            if A*a + 4*b < 69:
                direct += 1
                continue
            k, j = {2: (16, 13), 3: (19, 18), 4: (32, 25)}[a]
            assert j > b and F(1, j) - F(1, k) > F(a, 1300)
            for t in (j,k):
                positive(1,F(t-b,a),t)
            companion += 1
    print(direct, "direct and", companion, "companion tests at index 19.")
    assert direct + companion == 96 and 69*19**4 == 8_992_149 < N


if __name__ == "__main__":
    levels()
    grids()
    signed()
