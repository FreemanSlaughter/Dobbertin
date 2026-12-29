"""Check the endpoint inequalities and both directed rounding steps."""
from fractions import Fraction as F
from math import gcd
from descent import primes
from subfield import power_test

if not __debug__:
    raise SystemExit("Enable assertions.")

N = 20_620_000
P = primes(89)


def bound(p):
    if p <= 7:
        return 200_000
    if p <= 17:
        return 200*p**3+1
    if p == 19:
        return F(N,p)
    return 2000*p


def levels():
    steps = 0
    costs = {}
    for h in range(2,99):
        if h == 97:
            continue
        r = h
        while r > 1:
            p = next(p for p in P if r%p == 0)
            if p == 2:
                assert N >= 14*r
            else:
                assert p < 11 or r == p
                assert 63*p < bound(p) and r*bound(p) <= N
                costs[p] = max(costs.get(p,0), r*bound(p))
            steps += 1
            r //= p
    assert set(costs) == set(P[1:])
    print(steps, "ascending steps. Largest required degree by index:")
    print(" ".join(f"{p}={costs[p]}" for p in sorted(costs)))


def coefficients():
    for k,A,L,sign in [(17,"18.89","4.35",1),(17,"19.59","4.35",-1),
                       (10,"18.21","4.61",1)]:
        z = F(1,k)
        A,L = F(A),F(L)
        power_test((2/(1-z))**4,L,strict=True)
        if sign > 0:
            power_test((k*(3/(1-2*z))**3)**2,A-L/38,strict=True)
        else:
            power_test((k*(3/(1-2*z))**2)**2,A-L,strict=True)
    print("Three index-19 degree bounds passed.")


def endpoints():
    c = F(192,25)
    B = F(50,9)
    for p in P[1:]:
        if p > 19:
            break
        m = bound(p)
        assert m > 2200*p*p
        assert (26*p)**2 < 2*m
        # Both formulas evaluated with the larger coefficient at either join.
        for b in (F(2), B):
            assert p*p*(576/b+48*c+c*c*b) < m
        assert c*c*B*p*p < m
        h = 25*p+5
        assert F(24*p,h)+F(24,5)*p*h/m < 1
        t = 25*p if p == 19 else 26*p
        assert F(24*p,t)+c*p*t/(2*m) < 1
        if p < 19:
            assert m > 200*p**3
            # If T < 26p and D divides x, then D <= 5p.
            D = p
            while D <= 5*p:
                assert 26*c*p*p*D < m
                D *= p
        else:
            assert 8*p*(F(22,5)*p)**2 < m
            assert (5*p)**2 < m
            assert 30*p*5*p/m+F(405,440) < 1
            for q in range(22*p//5+1,5*p+1):
                for beta in range(1,q):
                    if gcd(beta,q) == 1:
                        x = pow(beta,-1,q)
                        assert x%p or (x-q)%p
    print("Short-vector, small-order and companion-vector endpoints passed.")


def slopes():
    p = 19
    m = bound(p)
    assert m > (24*p)**2
    ordinary = directed = 0
    for a in range(1,5):
        for b in range(1,25-a):
            for sign in (-1,1):
                if (a,b)==(4,20):
                    # w_* + u v, sign(y)*u in [0,1).
                    A,L = F("18.8"),F("4.8")
                    assert b*L-a*A == F("20.8")
                    assert (A+L)/24+(b*L-a*A)*p*p/m < 1
                    directed += 1
                elif (a,b,sign)==(4,19,-1):
                    A,L = F("18.21"),F("4.61")
                    assert b*L-a*A == F("14.75")
                    assert (A+L)/23+(b*L-a*A)*p*p/m < 1
                    directed += 1
                else:
                    A = F("18.89") if sign == 1 else F("19.59")
                    cost = a*A + F("4.35")*max(a,b)
                    assert cost <= F("158.21")
                    assert p**3*cost < m
                    ordinary += 1
    assert F("158.21")*p**4 == F("20618085.41") < N
    print(ordinary, "direct and", directed, "directed signed slopes passed.")


if __name__ == "__main__":
    levels()
    coefficients()
    endpoints()
    slopes()
