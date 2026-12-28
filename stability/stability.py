#!/usr/bin/env python3
"""Sufficient shift-stability tests for fractional Frobenius formulas."""
import argparse
from fractions import Fraction
import json
from functools import lru_cache
from math import gcd, isqrt
from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(ROOT / "templates"), str(ROOT / "secants")]
from standard import Template
from verify import degree_bound, field, pmul, ppow, prime_base, specialize, witness


def shift(v, j):
    """Coordinates of T^j*v for 0 <= j < ell."""
    return tuple((2*x if i < j else x) for i, x in
                 enumerate(v[-j:] + v[:-j]))


def binomials(p, q):
    """Find an exact representation p/q = a + b*T^k with odd a,b."""
    for j in range(1, len(p)):
        w = shift(q, j)
        # q and T^j*q are independent over the rationals.
        i = next(i for i in range(1,len(p)) if q[0]*w[i] != q[i]*w[0])
        B, rem = divmod(q[0]*p[i]-q[i]*p[0], q[0]*w[i]-q[i]*w[0])
        if not B or rem:
            continue
        a, rem = divmod(p[0]-B*w[0],q[0])
        if rem or not a % 2 or any(y != a*x+B*z for y,x,z in zip(p,q,w)):
            continue
        power = (B & -B).bit_length()-1
        g = gcd(j,len(p))
        yield a, B >> power, (j + power*len(p))//g, len(p)//g


def source(a, b, k, ell):
    if min(a,b) == 1:
        # All standard exceptions have already been removed.
        return "moving" if b == 1 else "positions"
    if min(a,b) < 0:
        return "signed" if max(a,b) == 1 else None
    if ell >= 3:
        return "blocks"
    H = a+b
    C = 8*(H-1)*(H+1)**2
    if (k >= (C*C).bit_length() or max(a,b) <= 15 or
            (k <= 13 and max(a,b) <= 255)):
        return "poles"
    if gcd(a*(a-1),b) == 1:
        q = 1 << k
        E = (a-1) & -(a-1)
        z = q*b*b-a*(a-1)
        J = z & -z
        t = Fraction(q*b+a*E-J,a-1+b*E)
        if (t not in (Fraction(q*b,a-1),Fraction(a,b)) and
                3*(min(J,E*(a+b))-a-1) < a*a+q*b*b-1):
            return "blocks"
    return None


def gold(v):
    nonzero = [x for x in v[1:] if x]
    return (abs(v[0]) == 1 and len(nonzero) == 1 and
            nonzero[0]*v[0] > 0 and abs(nonzero[0]).bit_count() == 1)


def recognize(p, q):
    if all(x*q[0] == y*p[0] for x,y in zip(p,q)):
        return {"source":"report-III", "rational":str(Fraction(p[0],q[0]))}
    if gold(p) and gold(q) and p[0] == q[0]:
        return {"source":"gold-duality"}
    for reciprocal,(v,w) in enumerate(((p,q),(q,p))):
        for a,b,k,ell in binomials(v,w):
            proof = source(a,b,k,ell)
            if proof:
                return {"source":proof, "reciprocal":bool(reciprocal),
                        "binomial":{"a":a,"b":b,"k":k,"ell":ell}}
    if len(p) <= 8:
        for v,w in ((p,q),(q,p)):
            if sum(map(abs,w)) == 1 and sum(map(abs,v)) == 3 and max(map(abs,v)) == 1:
                return {"source":"stability", "test":"signed triples"}
    for ell,limit,cap in [(2,9,18),(3,2,6),(4,1,4),(5,1,3)]:
        if (len(p) == ell and max(map(abs,p+q)) <= limit
                and max(sum(map(abs,p)),sum(map(abs,q))) <= cap):
            return {"source":"secants", "test":"coefficient range"}
    return None

def collision(n, d, mod):
    """A bounded deterministic search. Missing collisions prove nothing."""
    seen = {}
    for x in range(2, min(1 << n, 24*isqrt(1 << n)+2, 1 << 19), 2):
        a, b = ppow(x,d,mod), ppow(x+1,d,mod)
        y = seen.setdefault(a ^ b,x)
        if y == x:
            continue
        c = ppow(y,d,mod)
        if (pmul(a,x+1,mod) != pmul(b,x,mod) or
                pmul(a,y,mod) != pmul(c,x,mod)):
            witness(n,d,x,y,mod)
            return x,y


@lru_cache(None)
def library():
    data = {}
    for name in ("secants/witnesses.csv", "poles/witnesses.csv",
                 "stability/triples.csv"):
        for line in (ROOT / name).read_text().splitlines():
            n,d,x,y = map(int,line.split(","))
            data[n,d] = x,y
    return data


def product_test(p, q, limit):
    ell = len(p)
    ident = [[int(i == j) for j in range(ell)] for i in range(ell)]
    K = min(degree_bound(p,q,ident),
            degree_bound(tuple(-x for x in p),tuple(-x for x in q),ident))
    records = []
    product = 1
    for line in (ROOT / "secants" / "moduli.txt").read_text().splitlines():
        n,tail = map(int,line.split())
        if gcd(n,ell) > 1:
            continue
        prime = prime_base(n)
        if product % prime == 0:
            continue
        M = (1 << n)-1
        a,b = specialize(p,n),specialize(q,n)
        flip = gcd(b,M) != 1
        if flip:
            a,b = b,a
        if gcd(b,M) != 1:
            continue
        d = a*pow(b,-1,M) % M or M
        xy = library().get((n,d))
        if xy:
            witness(n,d,*xy,field(n,tail))
        elif n <= limit:
            xy = collision(n,d,field(n,tail))
        if xy:
            product *= prime
            records.append({"n":n,"prime":prime,"modulus_tail":tail,
                            "reciprocal":flip,"d":d,"inputs":xy})
            if 4*product > K*K:
                break
    return {"source":"secants","K":K,"prime_product":product,
            "passes":bool(records) and 4*product > K*K, "collisions":records}


def classify(ell,P,Q,limit=17):
    t = Template(ell,P,Q)
    if t.p == t.q:
        return {"status":"outside domain", "reason":"equal evaluations"}
    if t.matches:
        return {"status":"standard", "matches":t.matches,
                "stable_component":False}
    p,q = [tuple(v.get(i,0) for i in range(ell)) for v in (t.p,t.q)]
    info = recognize(p,q)
    stable = bool(info)
    if not stable and limit:
        info = product_test(p,q,limit)
        stable = info["passes"]
    L = t.s + ell*(t.H-1).bit_length()
    out = {"status":"stable" if stable else "open",
           "stable_component":True if stable else None, "evidence":info}
    if stable:
        out["bad_from_coprime_dimensions"] = 24*L+38*ell+1
    else:
        T = 96*L+336*ell
        out["prime_interval_if_no_stable_component"] = {"above":T,"through":4*T}
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("ell",type=int)
    parser.add_argument("P",type=json.loads)
    parser.add_argument("Q",type=json.loads)
    parser.add_argument("--search",type=int,default=17,choices=range(44),
                        metavar="0..43", help="Maximum new sample degree, default 17, 0 disables all sampling")
    args=parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    print(json.dumps(classify(args.ell,args.P,args.Q,args.search),indent=2))


if __name__ == "__main__":
    main()
