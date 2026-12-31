"""Finite checks for the progression vertical-cut argument, with assertions."""
import csv
from collections import Counter
from itertools import product
from math import gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

DIR = Path(__file__).resolve().parent
ROOT = DIR.parent / "progressions"
sys.path.insert(0, str(ROOT))
from verify import field


def count_critical(n, r, table):
    """Evaluate H_0 on every first entry. The other H_i are conjugates."""
    exp, log = table
    size = len(exp)
    total = 0
    for j in range(size):
        a, b, c = (exp[j * (1 << ((r*h) % n)) % size] for h in (1, 2, 3))
        if j == 0:  # X=1, and separately X=0, both give H=1.
            assert a == b == c == 1
        else:
            total += ((log[a]+log[b]+log[c] - log[a ^ 1] - log[b ^ 1] -
                       log[c ^ 1]) % size == 0)
    return total


def tables(n):
    size = (1 << n)-1
    for tail in range(3, 1 << n, 2):
        try:
            power = field(n, tail)
        except AssertionError:
            continue
        if power(2, size) == 1:
            a = 1
            exp, log = [], [-1]*(size+1)
            while log[a] == -1:
                log[a] = len(exp)
                exp.append(a)
                a <<= 1
                if a > size:
                    a ^= (1 << n) | tail
            if len(exp) == size:
                assert a == 1
                return exp, log
    raise AssertionError("No primitive field model")


def predicted(n, s):
    g = gcd(n, s)
    if n//g % 3 == 0:
        return (1 << (2*g)) + (1 << g)
    return 2 if not g % 2 else 0


def critical():
    tests = Counter()
    for n in range(3, 14):
        table = tables(n)
        actual = [count_critical(n, r, table) for r in range(n)]
        for ell in range(2, n):
            if gcd(ell, n) != 1:
                continue
            sigma = [(i+n) % ell for i in range(ell)]
            gamma = [(i+n)//ell for i in range(ell)]
            assert sum(gamma) == n and min(gamma) >= 1
            assert len({n*i % ell for i in range(ell)}) == ell
            for s in range(1, 2*n+1):
                if gcd(s, ell) != 1:
                    continue
                r = s*pow(ell, -1, n) % n
                assert actual[r] == predicted(n, s)
                tests['old' if gcd(n, 3*s) == 1 else
                      'extra' if not actual[r] else 'fixed'] += 1
            # Check the orbits of nontrivial strata and of cut subsets.
            for mask in range(1, (1 << ell)-1):
                assert mask != sum(((mask >> i) & 1) << sigma[i] for i in range(ell))
    print("Simultaneous critical loci", dict(tests))
    assert min(tests.values()) > 0


def coloring(ell, s):
    """Check every row between jumps and across every jump, exactly."""
    for b in range(1, 3*ell, 3):
        r = min(b*s % (3*ell), -b*s % (3*ell))
        if 2*ell < 3*r < 3*ell:
            break
    else:
        raise AssertionError("No valid slope")
    for phase in range(3*ell):
        old = [(b*i+phase)//ell % 3 for i in range(ell)]
        new = [(b*i+phase+1)//ell % 3 for i in range(ell)]
        shift = [(b*i+phase+b)//ell % 3 for i in range(ell)]
        assert shift == old[1:]+[(old[0]+1) % 3]
        for i in range(ell):
            stable = []
            for h in range(4):
                k, j = divmod(i+h*s, ell)
                if old[j] == new[j]:
                    stable.append((old[j]+k) % 3)
            assert set(stable) == {0, 1, 2}
    return b


def pivots():
    """Overestimate the missing rows. Match their required second pivots."""
    count = 0
    for ell in range(2, 13):
        later = [tuple({(i+j) % ell for j in (1, 2, 3)}) for i in range(ell)]
        for word in product(range(3), repeat=ell):
            count += 1
            owners = {}

            def claim(i, visited):
                for j in later[i]:
                    if word[j] != 2 or j in visited:
                        continue
                    visited.add(j)
                    if j not in owners or claim(owners[j], visited):
                        owners[j] = i
                        return True
                return False
            for i, value in enumerate(word):
                if not value and sum(word[j] for j in later[i]) >= 4:
                    assert claim(i, set())
    print("Zero patterns through length 12", count)


def rows():
    with (ROOT/'followup'/'vertical.csv').open() as f:
        raw = list(csv.reader(f))
    assert len(raw) == 8
    for row in raw[1:]:
        n, t, ell, s, bound, minors = map(int, row)
        assert 6 <= ell < n and s > 0 and gcd(ell, s) == gcd(n, 3*s*ell) == 1
        assert t == min(s*pow(ell, -1, n) % n, -s*pow(ell, -1, n) % n)
        assert not predicted(n, s) and minors > 0 and 0 < bound**2 < (1 << n)
        print((n, t), "slope", coloring(ell, s), "margin", (1 << n)-bound**2)
    assert tuple(map(int, raw[-1][:4])) == (127, 11, 12, 5)


if __name__ == '__main__':
    rows()
    critical()
    pivots()
