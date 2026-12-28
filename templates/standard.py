#!/usr/bin/env python3
"""Exact standard-family tests for fixed fractional Frobenius templates.

Examples:
    python3 standard.py 4 '[1,1,-1]' '[1]' --n 2201 --check
    python3 standard.py 1 '[1]' '[3]' --n 500 --n 501
    python3 standard.py --self-test

See standard.md for the number-field test and the finite-degree conventions.
"""
import argparse
import json
from math import gcd


# Sparse power basis of Z[theta], theta**ell = 2. No division in this ring
# is needed. A zero coefficient is always omitted from the dictionary.
def reduce_poly(ell, coefficients):
    result = {}
    for i, a in enumerate(coefficients):
        if a:
            carry, r = divmod(i, ell)
            result[r] = result.get(r, 0) + (a << carry)
    return {r: a for r, a in result.items() if a}


def multiply(ell, poly, terms):
    """Multiply a reduced polynomial by (power, coefficient) pairs."""
    result = {}
    for i, a in poly.items():
        for j, b in terms:
            carry, r = divmod(i + j, ell)
            result[r] = result.get(r, 0) + ((a * b) << carry)
    return {r: a for r, a in result.items() if a}


def representatives(ell, j):
    yield "Gold", [(0, 1), (j, 1)]
    yield "Kasami", [(0, 1), (j, -1), (2*j, 1)]
    if ell % 2 == 0:
        yield "Welch", [(0, 1), (ell//2, 3)]
    if ell % 4 == 0:
        yield "Niho", [(0, 1), (ell//4, 1), (ell//2, -1)]
    yield "Inverse", [(0, -1)]


def validate(poly):
    if (not isinstance(poly, (list, tuple)) or not poly
            or any(type(a) is not int for a in poly) or not poly[0] % 2):
        raise ValueError("expected a list of integers with odd constant term")
    last = max(i for i, a in enumerate(poly) if a)
    return tuple(poly[:last+1])


class Template:
    def __init__(self, ell, P, Q):
        if type(ell) is not int or ell < 1:
            raise ValueError("ell must be a positive integer")
        P, Q = validate(P), validate(Q)
        self.ell = ell
        self.s = max(len(P), len(Q)) - 1
        self.H = max(sum(map(abs, P)), sum(map(abs, Q)))
        self.p, self.q = reduce_poly(ell, P), reduce_poly(ell, Q)
        self.j = None
        self.matches = []
        if self.p == self.q:
            return
        orders = []
        for r in self.p.keys() | self.q.keys():
            a = abs(self.p.get(r, 0) - self.q.get(r, 0))
            if a:
                v2 = (a & -a).bit_length() - 1
                orders.append(r + ell*v2)
        self.j = min(orders)
        assert self.j > 0
        for family, terms in representatives(ell, self.j):
            if self.p == multiply(ell, self.q, terms):
                self.matches.append((family, False))
            elif self.q == multiply(ell, self.p, terms):
                self.matches.append((family, True))

    def report(self):
        return dict(ell=self.ell, j=self.j, s=self.s, H=self.H,
                    eventually_standard_at_primes=bool(self.matches),
                    matches=[dict(family=f, ratio="Q/P" if inv else "P/Q")
                             for f, inv in self.matches])

    def in_range(self, n):
        """Strict composite bound, compared with integer arithmetic only."""
        delta = n - 96*self.s - 336*self.ell
        exponent = 96*self.ell
        bits = self.H.bit_length()
        if delta <= exponent * (bits - 1):
            return False
        if delta >= exponent * bits:
            return True
        return delta >= (self.H ** exponent).bit_length()

    def specialize(self, n, e):
        for family, reciprocal in self.matches:
            k, shift = None, 0
            if family in ("Gold", "Kasami"):
                if gcd(self.j, n) != 1:
                    continue
                k = (self.j * e) % n
            elif family in ("Welch", "Niho"):
                assert n % 2 == 1
                shift = (n+1)//2
            elif family == "Inverse" and n % 2 == 0:
                continue
            return witness(family, reciprocal, shift, k)
        return None

    def dimension(self, n, check=False, show_d=False):
        if type(n) is not int or n < 2 or gcd(self.ell, n) != 1:
            raise ValueError("n must be at least 2 and coprime to ell")
        e, M = pow(self.ell, -1, n), (1 << n) - 1

        def evaluate(poly):
            return sum(a << ((r*e) % n) for r, a in poly.items()) % M

        q = evaluate(self.q)
        common = gcd(q, M)
        if common != 1:
            return dict(n=n, status="undefined", denominator_gcd_hex=hex(common))
        d = evaluate(self.p) * pow(q, -1, M) % M
        if self.in_range(n):
            method = "composite theorem"
            answer = self.specialize(n, e)
            if check:
                direct = search(n, d)
                if (direct is None) != (answer is None):
                    raise AssertionError("number-field and finite tests disagree")
                method += " + direct check"
        else:
            method = "direct"
            answer = search(n, d)
        result = dict(n=n, status="standard" if answer else "nonstandard",
                      method=method)
        if answer:
            verify(n, d, answer)
            result["witness"] = answer
        if show_d:
            result["d_hex"] = hex(d or M)
        return result


def witness(family, reciprocal, shift, k):
    out = dict(family=family, target="1/d" if reciprocal else "d", shift=shift)
    if k is not None:
        out["k"] = k
    return out


def value(n, family, k=None):
    """Conventional finite representatives, reduced modulo 2**n - 1."""
    M = (1 << n) - 1
    if family == "Gold":
        return ((1 << k) + 1) % M
    if family == "Kasami":
        return ((1 << (2*k)) - (1 << k) + 1) % M
    if family == "Dobbertin":
        return (sum(1 << (i*(n//5)) for i in range(1, 5)) - 1) % M
    if family == "Inverse":
        return M - 1
    t = n//2
    if family == "Welch":
        return ((1 << t) + 3) % M
    if family == "Niho":
        h = t//2 if t % 2 == 0 else (3*t+1)//2
        return ((1 << t) + (1 << h) - 1) % M
    raise ValueError("unknown family")


def verify(n, d, answer):
    family, k = answer["family"], answer.get("k")
    if family in ("Gold", "Kasami"):
        assert 1 <= k < n and gcd(n, k) == 1
    elif family == "Dobbertin":
        assert n % 5 == 0
    else:
        assert n % 2 == 1
    M = (1 << n) - 1
    target = pow(d, -1, M) if answer["target"] == "1/d" else d
    if (value(n, family, k) << answer["shift"]) % M != target:
        raise AssertionError("incorrect standard-family witness")


def search(n, d):
    """Direct orbit membership. Multiplication by two rotates n binary digits."""
    M = (1 << n) - 1
    targets = [(False, bin(d)[2:].zfill(n))]
    if gcd(d, M) == 1:
        targets.append((True, bin(pow(d, -1, M))[2:].zfill(n)))

    def candidates():
        if n % 2 == 1:
            for family in ("Inverse", "Welch", "Niho"):
                yield family, None
        if n % 5 == 0:
            yield "Dobbertin", None
        # The indices k and n-k differ only by a Frobenius shift.
        for k in range(1, n//2 + 1):
            if gcd(k, n) == 1:
                yield "Gold", k
                yield "Kasami", k

    for family, k in candidates():
        bits = bin(value(n, family, k))[2:].zfill(n)
        rotations = bits + bits[:-1]
        for reciprocal, target in targets:
            shift = rotations.find(target)
            if shift >= 0:
                return witness(family, reciprocal, shift, k)
    return None


def self_test():
    if not __debug__:
        raise RuntimeError("run self-tests without -O")
    for bad in ([], [0], [2, 1], [True], [1, 0.5], "3"):
        try:
            Template(1, bad, [1])
        except ValueError:
            pass
        else:
            raise AssertionError("invalid polynomial accepted")
    same = Template(2, [-1, 0, 1], [1])
    assert same.j is None and not same.matches
    assert same.dimension(7)["status"] == "nonstandard"
    try:
        same.dimension(6)
    except ValueError:
        pass
    else:
        raise AssertionError("noncoprime dimension accepted")

    three = Template(1, [3, 0], [1])
    assert three.matches == [("Gold", False), ("Kasami", False)]
    assert three.j == 1 and three.s == 0
    assert not three.in_range(488) and three.in_range(489)
    assert three.dimension(2, show_d=True)["d_hex"] == "0x3"
    assert three.dimension(500, check=True)["status"] == "standard"
    assert Template(1, [1], [3]).dimension(500)["status"] == "undefined"

    # Nontrivial common factor and a carry of two powers of theta**ell.
    gold = Template(3, [1, 3, -4], [1, -1])
    assert gold.j == 7 and gold.matches == [("Gold", False)]
    assert Template(3, [1, -1], [1, 3, -4]).matches == [("Gold", True)]
    for ell, P, family, j, n in (
        (3, [1, 0, 1], "Gold", 2, 1703),
        (3, [1, -1, 1], "Kasami", 1, 1703),
        (2, [1, 3], "Welch", 1, 1201),
        (4, [1, 1, -1], "Niho", 1, 2201),
        (4, [1, 1, -1], "Niho", 1, 2203),
        (1, [-1], "Inverse", 1, 501),
    ):
        for p, q in ((P, [1]), ([1], P)):
            t = Template(ell, p, q)
            assert t.j == j and t.in_range(n)
            result = t.dimension(n, check=True)
            assert result["witness"]["family"] == family
    for ell, P, n in ((3, [1, 0, 1], 1700), (1, [-1], 500), (1, [11], 701)):
        t = Template(ell, P, [1])
        assert t.in_range(n) and t.dimension(n, check=True)["status"] == "nonstandard"
    kasami = Template(3, [1, -1, 1], [1])
    assert kasami.dimension(1700, check=True)["witness"]["family"] == "Kasami"
    assert Template(1, [11], [1]).dimension(7)["witness"]["family"] == "Welch"
    dob = Template(1, [2**20 + 2**15 + 2**10 + 2**5 - 1], [1])
    assert not dob.matches and dob.dimension(25)["witness"]["family"] == "Dobbertin"

    # Compare the short direct search with all k and all rotation powers.
    for n in range(2, 11):
        M = (1 << n) - 1
        base = set()
        for k in range(1, n):
            if gcd(k, n) == 1:
                base.update((2**k + 1, 4**k - 2**k + 1))
        if n % 2 == 1:
            t = n//2
            h = (-pow(4, -1, n)) % n
            base.update((-1, 2**t + 3, 2**t + 2**h - 1))
        if n % 5 == 0:
            base.add(M//(2**(n//5) - 1) - 2)
        orbit = {(a << i) % M for a in base for i in range(n)}
        orbit.update(pow(a, -1, M) for a in list(orbit) if gcd(a, M) == 1)
        for d in range(M):
            answer = search(n, d)
            assert bool(answer) == (d in orbit)
            if answer:
                verify(n, d, answer)
    print("All standard-family tests passed.")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("ell", type=int, nargs="?")
    parser.add_argument("P", nargs="?", help="JSON integer list, constant first")
    parser.add_argument("Q", nargs="?", help="JSON integer list, constant first")
    parser.add_argument("--n", type=int, action="append", default=[],
                        help="test this degree as well (repeatable)")
    parser.add_argument("--check", action="store_true",
                        help="cross-check large-degree decisions by a direct orbit scan")
    parser.add_argument("--show-d", action="store_true",
                        help="include the positive exponent in hexadecimal")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        if args.ell is not None or args.n or args.show_d or args.check:
            parser.error("--self-test takes no other arguments")
        self_test()
        return
    if args.ell is None or args.P is None or args.Q is None:
        parser.error("supply ell, P and Q, or use --self-test")
    if not args.n and (args.check or args.show_d):
        parser.error("--check and --show-d require --n")
    try:
        test = Template(args.ell, json.loads(args.P), json.loads(args.Q))
        report = test.report()
        if args.n:
            report["dimensions"] = [test.dimension(n, args.check, args.show_d)
                                    for n in args.n]
        print(json.dumps(report, indent=2))
    except ValueError as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
