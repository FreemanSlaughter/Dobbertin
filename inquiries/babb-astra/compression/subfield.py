"""Exact arithmetic for prime-to-index descent. No floating point operations."""
from fractions import Fraction as F
from math import gcd
from descent import primes

if not __debug__:
    raise SystemExit("Enable assertions.")


def power_test(base, exponent, *, strict=False):
    # Prove log2(base) <= exponent by clearing its denominator.
    a, b = base**exponent.denominator, 2**exponent.numerator
    assert a < b if strict else a <= b


def coefficients():
    for den, sign, A, L in [
            (8,1,F('18.8'),F('4.8')), (8,-1,F('18.8'),F('4.8')),
            (16,1,F('18.7'),F('4.38')), (16,-1,F('19.5'),F('4.38')),
            (10,1,F('18.12'),F('4.61')),
            (128,1,F(30),F('4.05')), (128,-1,F(30),F('4.05'))]:
        p = 3 if den in (8,128) else 89
        z = F(1,den)
        # L = 4 log_2(2/(1-z)). Use its proved upper bound elsewhere.
        power_test((2/(1-z))**4, L, strict=True)
        base = 3/(1-2*z)
        if sign == 1:
            power_test((den*base**3)**2, A-L/(2*p))
        else:
            power_test((den*base**2)**2, A-L)
    print("Seven degree-list bounds passed.")


def slopes():
    total = 0
    for p in primes(89)[1:]:
        m = 112300000 if p == 89 else 100000000
        assert 10**10 > m*(89 if p == 89 else 98)
        assert F(24,25)+F(192*p*p,m)<1
        assert (F('43.2')*p)**2 < m
        assert F('23.6')/24+F(192,25)*24*p*p/m < 1
        for a in range(1,5):
            for b in range(1,24-a):
                D = p
                while a % D == 0 and b % D == 0:
                    D *= p
                C = F('19.2')*a+F('4.8')*max(a,b)
                assert C <= 168
                total += 2
                if p != 89:
                    assert p**2*D*C < m
                    continue
                assert D == p and 159*p**3 < m
                assert F('18.7')*a+F('4.38')*max(a,b) <= F('158.02')
                if a+b <= 22:
                    assert F('19.5')*a+F('4.38')*max(a,b) <= F('156.84')
                else:
                    assert m > (23*p)**2
                    assert F('22.73')/23+F(84*p*p,m)<1
    print(total, "signed short slopes checked.")


def transition():
    # Small-order triple bound and the alternative signed relation.
    assert 8*89*(F(21,5)*89)**2 < 100000000
    assert 445**2 < 100000000
    assert F(30*89*445,100000000)+F(405,420) < 1
    tested = 0
    for p in primes(89)[1:]:
        for q in range(21*p//5+1,5*p+1):
            for beta in range(1,q):
                if gcd(beta,q) != 1:
                    continue
                j = pow(beta,-1,q)
                x = j if j%p else j-q
                assert 0 < abs(x) < q and x%p and (beta*x-1)%q == 0
                tested += 1
    print(tested, "signed inverses in the transition range checked.")


def ties():
    # Work with actual labels modulo p*m0 after restriction from p*h*m0.
    pairs = adjacent = carries = 0
    for p in (3,5,7,11):
        for m0 in range(6,26):
            n0 = p*m0
            for h in range(1,7):
                if not h%p:
                    continue
                m = m0*h
                for A in range(1,p):
                    for B in range(p):
                        for j in range(p):
                            for r in (1,2,m0-1):
                                t = r+j*m0
                                if B:
                                    S = {z%n0 for z in (0,A*m,t,t+B*m)}
                                    assert len(S) == 4
                                    pairs += 1
                                S = {z%n0 for z in (0,A*m,1+B*m,t)}
                                assert (len(S)<4) == ((t-1-B*m)%n0 == 0)
                                adjacent += 1
                                if len(S)<4:
                                    T = {0,A*m%n0,(2+B*m)%n0}
                                    assert len(T) == 3
                                    assert all((z+1)%n0 not in T for z in T)
                                    carries += 1
    print(pairs, "pairs,", adjacent, "adjacent patterns,", carries, "ties checked.")


if __name__ == "__main__":
    coefficients()
    slopes()
    transition()
    ties()
