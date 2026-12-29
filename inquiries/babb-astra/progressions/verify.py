#!/usr/bin/env python3
"""Check the direct witnesses, bound inequalities and union of the case lists."""
import argparse
import csv
import hashlib
import io
from collections import Counter, defaultdict
from functools import cache
from math import gcd, isqrt
from pathlib import Path

from parity.verify import CASES
from campaign.lifts import lifts
from campaign.relations import DIGEST as CAMPAIGN_DIGEST

ROOT = Path(__file__).resolve().parent
SOURCE = "geometry/remaining.csv"
# ac0276fb160c259711b9bc7a36237ddfef3334c5, quartic-progressions/remaining.csv
DIGEST = "dbc88f63150a9d3d0fd678b9238772662160f588e816b647aafd58bc1cf574ae"

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def records(name, header):
    with (ROOT / name).open(newline="") as stream:
        rows = csv.reader(stream)
        assert next(rows) == header.split(",")
        yield from rows


@cache
def field(n, tail):
    """Return ordinary binary exponentiation in the certified field."""
    assert 0 < tail < 1 << n
    modulus = (1 << n) | tail

    def times(a, b):
        result = 0
        while b:
            bit = b & -b
            result ^= a << (bit.bit_length() - 1)
            b ^= bit
        while result.bit_length() > n:
            result ^= modulus << (result.bit_length() - 1 - n)
        return result

    def power(a, exponent):
        result = 1
        while exponent:
            if exponent & 1:
                result = times(result, a)
            a = times(a, a)
            exponent >>= 1
        return result

    # Factors of Z^(2^n)+Z have degrees dividing n. Exclude every
    # proper divisor by the polynomial gcd test, also for subfields.
    assert power(2, 1 << n) == 2
    assert modulus & 1 and modulus.bit_count() & 1
    for j in range(2, n):
        if n % j == 0:
            a, b = modulus, power(2, 1 << j) ^ 2
            while b:
                while a.bit_length() >= b.bit_length():
                    a ^= b << (a.bit_length() - b.bit_length())
                a, b = b, a
            assert a == 1
    return power


def check_collision(n, t, tail, u, v):
    power = field(n, tail)
    x, y = int(u, 16), int(v, 16)
    assert 0 <= x < 1 << n and 0 <= y < 1 << n and x ^ y > 1
    d = sum(1 << (j*t % n) for j in range(4))
    assert power(x, d) ^ power(x ^ 1, d) == power(y, d) ^ power(y ^ 1, d)
    return x ^ y


def output(name, header, rows, write):
    data = io.StringIO()
    writer = csv.writer(data, lineterminator="\n")
    writer.writerow(header.split(","))
    writer.writerows(rows)
    expected = data.getvalue().encode("ascii")
    if write:
        (ROOT / name).write_bytes(expected)
    assert (ROOT / name).read_bytes() == expected, name


def main(write):
    assert hashlib.sha256((ROOT / SOURCE).read_bytes()).hexdigest() == DIGEST
    source = [tuple(map(int, row)) for row in records(SOURCE, "n,t")]
    assert source == sorted(set(source)) and len(source) == 229
    methods = {p: [] for p in source}
    for n, t in source:
        assert n >= 5 and all(n % j for j in range(2, isqrt(n) + 1))
        assert 1 <= t <= n//2

    increments = {}
    direct = set()
    for name, path in (("short", "short/witnesses.csv"),
                       ("orbits", "orbits/witnesses.csv"),
                       ("gemini", "followup/gemini.csv"),
                       ("algebra", "followup/algebra.csv")):
        for a, b, c, u, v in records(path, "n,t,tail,x,y"):
            n, t, tail = int(a), int(b), int(c)
            pair = (n, t)
            assert pair in methods and pair not in direct
            increments[pair] = {check_collision(n, t, tail, u, v)}
            methods[pair].append(name)
            direct.add(pair)
    assert all(p in direct for p in source if p[0] == 67 or p[1] <= 8)

    for a, b, c, u, v in records("followup/repeats.csv", "n,t,tail,x,y"):
        pair = int(a), int(b)
        assert pair in direct
        step = check_collision(*pair, int(c), u, v)
        assert step not in increments[pair]
        increments[pair].add(step)
    assert increments[97, 15] == {10, 12, 14}

    # These checks audit the use of each bound. The companion programs
    # in geometry/ and newton/ independently recompute the coefficients.
    for name, path in (("flags", "geometry/flags.csv"), ("newton", "newton/bounds.csv")):
        for row in records(path, "n,t,ell,s,bound"):
            n, t, ell, s, bound = map(int, row)
            pair = (n, t)
            assert pair in methods and name not in methods[pair]
            assert 2 <= ell < n and 0 < s and gcd(ell, s) == 1
            assert s == min(ell*t % n, -ell*t % n)
            q = 1 << n
            if name == "flags":
                assert bound >= 4 and (bound-4)**2 * q < (q-1)**2
            else:
                assert 0 <= bound and bound**2 < q
            methods[pair].append(name)

    # parity/verify.py regenerates these parities with the transfer program.
    for (n, t), (k, odd) in CASES.items():
        assert (n, t) in methods and k*t % n in (1, n-1) and odd in (0, 1)
        if odd:
            methods[n, t].append("parity")

    # Reconstruct the starting list of the follow-up (Astra e70659b).
    initial = [p for p in source if not set(methods[p]) - {"gemini", "algebra"}
               or (p in {(79, 8), (83, 8)} and methods[p] == ["short"])]
    checkpoint = "followup/input.csv"
    digest = "2a06246b3489d68ac5bdef3e746dec310580c4d0bf5ad391520e3ca06b1bf571"
    assert hashlib.sha256((ROOT / checkpoint).read_bytes()).hexdigest() == digest
    output(checkpoint, "n,t", initial, False)
    assert len(initial) == 75
    for row in records("followup/vertical.csv", "n,t,length,s,bound,minors"):
        n, t, ell, s, bound, minors = map(int, row)
        assert 2 <= ell < n and gcd(ell, s) == gcd(n, 3*ell*s) == 1
        assert 0 < s == min(ell*t % n, -ell*t % n)
        assert minors > 0 and 0 <= bound and bound**2 < 1 << n
        assert "vertical" not in methods[n, t]
        methods[n, t].append("vertical")

    prior = [p for p in source if not methods[p]]
    assert hashlib.sha256((ROOT/'campaign/input.csv').read_bytes()).hexdigest()==CAMPAIGN_DIGEST
    output("campaign/input.csv","n,t",prior,False)
    assert len(prior)==39
    extra = list(records("campaign/witnesses.csv","n,t,tail,x,y"))
    jobs = list(records("campaign/jobs.csv","method,n,t,a,b,c"))
    for (a,b,c,u,v), (method,jn,jt,x,y,z) in zip(extra,jobs,strict=True):
        n,t,tail = int(a),int(b),int(c)
        step = check_collision(n,t,tail,u,v)
        assert (n,t) in prior and (n,t) not in direct and (a,b)==(jn,jt)
        x,y,z = int(x),int(y),int(z)
        if method=="gpu":
            assert 24<=x<=47 and 0<=y<1<<64 and z==0
        elif method=="skew":
            assert x*t%n in (y,n-y) and gcd(x,n)==gcd(x,y)==1 and step==z
        elif method=="univariate":
            assert x==step and y==z==0
        else:
            raise AssertionError(method)
        methods[n,t].append(method)
        direct.add((n,t))
    covered_by_lift = set()
    for n, t, method, bound in lifts():
        assert (n, t) in prior and (n, t) not in covered_by_lift
        assert 0 < bound**2 < 1 << n
        methods[n,t].append(method)
        covered_by_lift.add((n, t))
    assert len(covered_by_lift) == 6
    print(f"Verified {len(direct)} explicit derivative collisions.")
    remaining = [p for p in source if not methods[p]]
    print("By method, including overlaps:", dict(Counter(m for ms in methods.values() for m in ms)))
    print("By exact combination:", dict(Counter("+".join(ms) for ms in methods.values() if ms)))
    print(f"{len(source) - len(remaining)} of {len(source)} covered, {len(remaining)} remaining.")
    steps = defaultdict(list)
    for n, t in remaining:
        steps[n].append(t)
    for n, ts in steps.items():
        print(n, len(ts), ts)
    output("coverage.csv", "n,t,methods",
           [(n, t, "+".join(methods[n, t]) or "open") for n, t in source], write)
    output("remaining.csv", "n,t", remaining, write)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate both summary CSV files")
    main(parser.parse_args().write)
