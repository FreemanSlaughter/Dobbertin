"""Regenerate the transfer counts, with independent small-field tests."""
from collections import Counter
from math import gcd
from pathlib import Path
import subprocess
import sys

if not __debug__:
    raise SystemExit('Run without -O')

# Primitive elements are unnecessary. The verifier checks irreducibility.
TAILS = {4: 3, 5: 5, 6: 3, 7: 3, 8: 29, 9: 17, 11: 5, 13: 27}
CASES = {
    # (n,t): (k, parity)
    (67, 19): (7, 1),
    (67, 25): (8, 0),
    (71, 9): (8, 1),
    (73, 9): (8, 0),
    (79, 10): (8, 1),
}


def field(n):
    modulus = (1 << n) | TAILS[n]

    def multiply(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x >> n:
                x ^= modulus
        return z

    def power(x, d):
        z = 1
        while d:
            if d & 1:
                z = multiply(z, x)
            x = multiply(x, x)
            d >>= 1
        return z

    # Every nonzero class has an inverse, including in composite dimensions.
    assert all(power(x, (1 << n) - 1) == 1 for x in range(1, 1 << n))
    return power


def collisions(n, d, power):
    sizes = Counter(power(x, d) ^ power(x+1, d)
                    for x in range(0, 1 << n, 2))
    return sum(c*(c-1)//2 for c in sizes.values())


def partitions(n, degrees):
    # Assign each position to a nonempty block or start a new block.
    # An image test at a leaf checks whether each bit occurs once.
    M = (1 << n) - 1
    images = [[(-d*i) % M for i in range(M)] for d in degrees]
    total = [0]*len(degrees)
    blocks = []

    def visit(bit):
        if bit == 1 << n:
            if len(blocks) == 4:
                a, b, c, d = blocks
                for j, row in enumerate(images):
                    if row[a] + row[b] + row[c] + row[d] == M and (
                            row[a] | row[b] | row[c] | row[d]) == M:
                        total[j] += 1
            return
        if len(blocks) < 4:
            blocks.append(bit)
            visit(bit << 1)
            blocks.pop()
        for i in range(len(blocks)):
            blocks[i] ^= bit
            visit(bit << 1)
            blocks[i] ^= bit

    visit(1)
    return total


def all_units():
    # A check of the general congruence, including exponents outside
    # the four-term progression family. The transfer is not used here.
    checked = 0
    for n in range(4, 10):
        power = field(n)
        m = (1 << n) - 1
        degrees = [d for d in range(1, m) if gcd(d, m) == 1]
        for d, p in zip(degrees, partitions(n, degrees), strict=True):
            assert p % 2 == collisions(n, d, power) % 2, (n, d)
            checked += 1
    assert checked == 760
    print('Checked all 760 unit exponents in dimensions 4 through 9.')


def main(program):
    all_units()
    table = {}
    for k in range(1, 9):
        limit = {7: 67, 8: 79}.get(k, 13)
        out = subprocess.check_output([program, str(k), str(limit)], text=True)
        for line in out.splitlines():
            a, n, t, p = map(int, line.split(','))
            assert a == k and 5 <= n <= limit and n % 2
            assert 0 < t <= n//2 and (k*t) % n in (1, n-1)
            assert (k, n) not in table and p in (0, 1)
            table[k, n] = t, p
        assert all((k, n) in table for n in range(5, limit+1, 2)
                   if gcd(k, n) == 1)
    print('n t k parity')
    for (n, t), (k, p) in CASES.items():
        assert table[k, n] == (t, p)
        print(n, t, k, p)
    print('n t partitions collisions parity')
    for n in (5, 7, 11, 13):
        power = field(n)
        degrees = [sum(1 << (j*t % n) for j in range(4))
                   for t in range(1, n//2 + 1)]
        totals = partitions(n, degrees)
        for t, (d, p) in enumerate(zip(degrees, totals), 1):
            c = collisions(n, d, power)
            print(n, t, p, c, p % 2)
            assert p % 2 == c % 2
            assert (t, p % 2) in {table[k, n] for k in range(1, 9)
                                  if (k, n) in table}
        for k in range(1, 9):
            if (k, n) in table:
                t, p = table[k, n]
                assert p == totals[t-1] % 2
    print('All checks passed.')


if __name__ == '__main__':
    main(Path(sys.argv[1] if len(sys.argv) > 1 else 'parity').resolve())
