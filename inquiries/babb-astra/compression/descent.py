"""Check constants, short sieves, and index reductions in the lift argument."""
from fractions import Fraction as F
from math import factorial, gcd, isqrt, prod

if not __debug__:
    raise SystemExit("Use Python with assertions enabled.")


def prime(p):
    return p >= 2 and all(p % i for i in range(2, isqrt(p)+1))


def primes(end):
    return [q for q in range(2, end+1) if prime(q)]


def elementary():
    m = 2**42
    assert 99*m == 435406604599296
    assert 16**2 * 2 < 24**2
    assert 2*(900*89+F(25,2)**2*240) < 490**2
    assert m*factorial(23) < 34**23
    assert 89*490*34 < 2**21
    assert 25*16 < 432
    assert 12*89 < 1100
    assert 12*89*446**2 < 1100*2**21
    J = isqrt(m)//1100
    assert J == 1906
    assert J*F(4,15)*(1-sum(F(1,p) for p in primes(37)[3:])) > 80
    assert prod(primes(41)) == 304250263527210
    assert isqrt(prod(primes(41)))//1100 > 2*8*2**7*7 == 14336
    print("Elementary signed relation constants passed.")


def sieve(k, length):
    """Can k primes, one class each, cover the entire interval?"""
    # Any large prime can be replaced by a fresh singleton. For a fixed
    # small prime form bit masks for all classes with at least two members.
    blocks = []
    for p in primes(length-1):
        blocks.append([sum(1 << j for j in range(a, length, p))
                       for a in range(min(p, length-p))])
    nodes = 0

    def covered(mask, budget, start):
        nonlocal nodes
        nodes += 1
        size = mask.bit_count()
        if size <= budget:
            return True
        if not budget:
            return False
        # Spend up to one class per prime, overestimating by ignoring overlaps.
        caps = [max((mask & b).bit_count() for b in options)
                for options in blocks[start:]]
        if sum(sorted(caps+[1]*budget, reverse=True)[:budget]) < size:
            return False
        # Enumerate the first prime actually used on two or more survivors.
        for i in range(start, len(blocks)):
            cap = caps[i-start]
            if cap < 2:
                continue
            if cap + sum(sorted(caps[i-start+1:]+[1]*budget,
                                reverse=True)[:budget-1]) < size:
                continue
            for b in blocks[i]:
                hit = mask & b
                if hit.bit_count() >= 2 and covered(mask ^ hit, budget-1, i+1):
                    return True
        return False

    assert not covered((1 << length)-1, k, 0)
    print(f"{k} primes cannot cover {length} consecutive integers ({nodes} nodes).")


def sharp():
    assert 16**5 < 2**6*7**5
    assert prod(primes(23)) == 223092870
    assert prod(primes(31)) == 200560490130
    assert prod(primes(37)) > 2**42
    assert F(43,20)**4 * 3 > 64
    # C(z) <= (24/5)*sqrt(2)*length in the (4x,y) coordinates.
    c2 = 2*F(24,5)**2
    assert 89**2*c2*F(43,20)**2*3200000000 < 223092870**2
    assert 3200000000 < 15*223092870
    assert 89*625000000 <= 56000000000 and 99*560000000 <= 56000000000
    for p, m, K in [(83,560000000,34), (89,625000000,34),
                    (89,3200000000,46), (89,200000000000,300)]:
        # Horizontal case. Separate l>=r and l<r. Use q in [5p, 43 sqrt(m)/80].
        Q = F(43,80)
        assert (12*K*p*Q)**2 < m
        assert F(24,5)*2*K*p*5*p < F(m,25)
        assert (F(24,5)*p*(2*K*Q+1/Q))**2 < m
        # Long vector v. A convex function of lambda^2/m.
        for b in [F(1,100), F(43,20)**2]:
            assert p*p*c2*(16/b+F(K*K,4)*b) < m
        # Short v, exceptional slope 4, and other slopes.
        assert 576*F(192,125)*p**3 < m
        assert 640 > K
        for b in [F(125,168*p), F(1,64)]:
            assert p*p*(576/b+48*F(96*K,25)+F(96*K,25)**2*b) < m
        print("Strict bounds passed at",p,m,K)
    for k,K in [(8,34),(10,46),(12,300)]:
        sieve(k,K)


def indices():
    # Use the larger range q <= 5p for the alternative signed estimate.
    assert 560000000 > 445*8*89*445
    assert 100000000 > 8*89*(F(21,5)*89)**2
    assert max(q for h in range(1,99) if h != 97
               for q in primes(h) if h % q == 0) == 89
    powers = pairs = prime_cases = 0
    for p in primes(89)[1:]:
        for q in range(1, 5*p+1):
            if q == 1:
                prime_cases += 1
            elif q % p == 0:
                r = 1
                while q % (r*p) == 0:
                    r *= p
                assert r == p or (r == p*p and p in (3,5))
                if 5*q <= 21*p:
                    assert r == p or (r == p*p and p == 3)
                assert gcd(q//r,p) == 1 and gcd(q,p*r) == r
                powers += 1
            else:
                r = next(j for j in primes(q) if q % j == 0)
                assert p != r and gcd(q,p*r) == r
                x,y = sorted((p,r))
                assert x <= 151 and y <= max(151,5*x)
                pairs += 1
    print("Small orders (prime, prime power, two primes):",prime_cases,powers,pairs)


if __name__ == "__main__":
    elementary()
    indices()
    sharp()
