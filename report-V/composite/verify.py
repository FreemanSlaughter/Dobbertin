#!/usr/bin/env python3
"""Verify all reflected single runs for odd composite n <= 1023."""
import csv
from math import gcd
from pathlib import Path

LIMIT = 1023
SPREAD = tuple(
    sum(((a >> i) & 1) << (2 * i) for i in range(8)).to_bytes(2, "little")
    for a in range(256)
)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def poly_gcd(a, b):
    """Greatest common divisor in F2[X], one leading term at a time."""
    while b:
        if a.bit_length() < b.bit_length():
            a, b = b, a
        if b:
            a ^= b << (a.bit_length() - b.bit_length())
    return a


class Field:
    def __init__(self, n, tail):
        self.n = n
        self.tail = tail
        self.size = 1 << n
        self.mask = self.size - 1
        require(0 < tail < self.size, f"out-of-range tail, n={n}")
        self.offsets = [j for j in range(tail.bit_length()) if (tail >> j) & 1]
        # X^(2^n)-X is square-free and its factors have degrees dividing n.
        # Rule out every proper divisor of n, including degree 1.
        w = 2
        for i in range(1, n + 1):
            w = self.square(w)
            if i < n and n % i == 0:
                require(poly_gcd(w ^ 2, self.size | tail) == 1,
                        f"factor of degree dividing {i} in degree {n}")
        require(w == 2, f"Frobenius test failed, n={n}")

    def reduce(self, v):
        while v > self.mask:
            high = v >> self.n
            v &= self.mask
            for j in self.offsets:
                v ^= high << j
        return v

    def square(self, x):
        buf = x.to_bytes((x.bit_length() + 7) // 8, "little")
        return self.reduce(int.from_bytes(b"".join(SPREAD[b] for b in buf), "little"))

    def product(self, x, y):
        out = 0
        while y:
            out ^= x << ((y & -y).bit_length() - 1)
            y &= y - 1
        return self.reduce(out)

    def difference(self, x, t):
        z = x
        for _ in range(t):
            z = self.square(z)
        return z ^ x

    def check(self, x, y, t):
        where = f"n={self.n}, t={t}"
        require(1 < x < self.size and 1 < y < self.size and (x ^ y) > 1,
                "dependent inputs, " + where)
        lhs = self.product(self.difference(x, t), self.square(y) ^ y)
        rhs = self.product(self.difference(y, t), self.square(x) ^ x)
        require(lhs == rhs, "failed derivative identity, " + where)


def verify():
    fields = {}
    certified = set()
    path = Path(__file__).with_name("witnesses.csv")
    with path.open(encoding="ascii", newline="") as stream:
        for line, row in enumerate(csv.reader(stream), start=1):
            require(len(row) == 5, f"wrong field count in row {line}")
            n, tail, t, x = map(int, row[:4])
            y = int(row[4], 16)
            require(7 <= n <= LIMIT and n % 2 and 3 <= t <= n // 2,
                    f"out-of-range index in row {line}")
            require((n, t) not in certified, f"duplicate in row {line}")
            if n not in fields:
                fields[n] = Field(n, tail)
            require(fields[n].tail == tail, f"tail changed in row {line}")
            fields[n].check(x, y, t)
            certified.add((n, t))

    # Induct on n. Every proper subfield of an odd composite dimension
    # in this range has dimension at most floor(LIMIT / 3).
    checked = set()
    composites = subfields = gcd_cases = direct = primes = 0
    for n in range(3, LIMIT + 1, 2):
        proper = [m for m in range(3, n, 2) if n % m == 0]
        if not proper and n > LIMIT // 3:
            continue
        if proper:
            composites += 1
        for t in range(3, n // 2 + 1):
            if gcd(t, n) > 1 or gcd(t - 1, n) > 1:
                gcd_cases += 1
            elif any((m, min(t % m, m + 1 - t % m)) in checked for m in proper):
                subfields += 1
            else:
                require((n, t) in certified, f"missing certificate for {(n, t)}")
                certified.remove((n, t))
                if proper:
                    direct += 1
                else:
                    primes += 1
            checked.add((n, t))
    require(not certified, "unexpected extra certificate")
    print(f"Verified {composites} odd composite dimensions through {LIMIT}.")
    print(f"Reflected cases: {gcd_cases} gcd, {subfields} subfield, {direct} direct.")
    print(f"Also checked {primes} prime subfield certificates.")


if __name__ == "__main__":
    verify()
