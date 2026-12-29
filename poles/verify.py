"""Check the pole conditions and collision certificates for the quadratic case."""
from collections import Counter
from functools import lru_cache
from math import gcd
from pathlib import Path
import importlib.util

HERE = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("secant_checks",
                                              HERE.parent / "secants" / "verify.py")
checks = importlib.util.module_from_spec(spec)
spec.loader.exec_module(checks)


@lru_cache(None)
def totient(n):
    out = n
    d = 2
    while d*d <= n:
        if n % d == 0:
            out -= out // d
            while n % d == 0:
                n //= d
        d += 1
    if n > 1:
        out -= out // n
    return out


@lru_cache(None)
def allowed(d, p):
    assert d > 0
    order = 1
    while d % 2 == 0:
        d //= 2
        order = (order * 2) % p
        if order == 1:
            return False
    return d % p != 0 and totient(d) % p != 0


def prove(a, b, k, fields, witnesses):
    qb = b << k
    test = [a, b, a + qb - 1, qb]
    if gcd(a, b) > 1:
        test.extend([a - 1, qb - 1])
    r = gcd(a,b)
    poles = [(b-r,qb,b), (r-1,qb-1,b), (a-r,a,a),
             (r-1,a-1,a), (1,a+qb-1,1)]
    degree = a*a + (b*qb) - 1 - 2*(r-1)
    assert degree == sum(t*v for t,v,_ in poles)
    for p in fields:
        d = (a + (b << ((k*pow(2,-1,p)) % p))) % ((1 << p) - 1)
        key = (p, d or ((1 << p) - 1))
        if key not in witnesses:
            continue
        if k <= 13:
            if all(allowed(n, p) for n in test):
                return key
            continue
        weight = sum(t*v for t,v,z in poles if t and totient(z) % p
                     and allowed(v,p))
        if 2*weight > degree:
            return key
    raise AssertionError((a, b, k))


def main():
    if not __debug__:
        raise SystemExit("Run without -O.")
    fields = {}
    for line in (HERE/"moduli.txt").read_text().splitlines():
        p, tail = map(int, line.split())
        assert checks.prime_base(p) == p and p not in fields
        fields[p] = checks.field(p, tail)
    witnesses = set()
    for line in (HERE/"witnesses.csv").read_text().splitlines():
        p, d, x, y = map(int, line.split(","))
        checks.witness(p, d, x, y, fields[p])
        assert (p, d) not in witnesses
        witnesses.add((p, d))
    print("Verified", len(witnesses), "finite field witnesses.")
    used, counts = set(), Counter()
    for k in range(1,14,2):
        for a in range(3,256,2):
            for b in range(3,256,2):
                key = prove(a, b, k, fields, witnesses)
                counts[key[0]] += 1
                used.add(key)
    assert sum(counts.values()) == 112903
    for a in range(3,16,2):
        for b in range(3,16,2):
            C = 8*(a+b-1)*(a+b+1)**2
            for k in range(15,(C*C).bit_length(),2):
                key = prove(a,b,k,fields,witnesses)
                counts[key[0]] += 1
                used.add(key)
    print("Prime frequencies", sorted(counts.items()))
    print("Used",len(used),"witnesses.")
    assert used == witnesses
    assert sum(counts.values()) == 113314
    from fractions import Fraction
    B = 3 + (8*509*511**2)**2 * Fraction(20,9)**26
    print("Certified", sum(counts.values()), "triples. Uniform threshold", int(B*B).bit_length())


if __name__ == "__main__":
    main()
