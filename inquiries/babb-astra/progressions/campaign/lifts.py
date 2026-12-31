"""Check pinned progression lifts and reconstruct the single-row slice loss."""
import csv
from hashlib import sha256
from math import gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Enable assertions.")

ROOT = Path(__file__).resolve().parent


def signed_rows(name, digest, header):
    data = (ROOT/name).read_bytes()
    assert sha256(data).hexdigest() == digest
    rows = list(csv.reader(data.decode("ascii").splitlines()))
    assert rows[0] == header.split(",")
    return rows[1:]


def relation(n, t, ell, s):
    assert n > ell >= 4 and 0 < t < n-t
    assert s == min(ell*t % n, -ell*t % n)
    assert gcd(n, 3*s*ell) == gcd(ell, s) == 1
    return [[1 << ((i*s % ell + j*s)//ell) for j in (1, 2, 3)]
            for i in range(ell)]


def lifts():
    rows = signed_rows("slices.csv",
                       "5ba7cc16752722bdfc8196aa4b81c7d25db1eefd7e1578ef146bda806f61e3c9",
                       "shortened,none,X,Y,XY")
    assert [r[0] for r in rows] == ["none", "X", "Y", "XY"]
    (base, x, y, xy), (_, sx, _, sx2), (_, _, sy, sy2), (_, _, _, both) = (
        map(int, r[1:]) for r in rows)
    assert relation(97, 22, 9, 4)[2] == [2, 2, 4]
    # Subtract the two losses and restore their intersection.
    bound = base - (x-sx) - (y-sy) + (xy-sx2-sy2+both)
    assert bound == 387692311118271 and 0 < bound**2 < 2**97 < base**2
    yield 97, 22, "slices", bound
    rows = signed_rows("powers.csv",
                       "ab8a4d905b52eafbd9968fae5c259742b06131ad746494d2abc13814bc1c90ea",
                       "n,t,length,s,selected_mask,minors,bound")
    assert len(rows) == 5
    for r in rows:
        n, t, ell, s, mask, minors, bound = map(int, r)
        slots = relation(n, t, ell, s)
        assert minors > 0 and 0 < mask < 1 << ell
        for i, (a, b, c) in enumerate(slots):
            if mask >> i & 1:
                assert a >= 2 and b % a == c % a == 0
        assert bound > 0 and bound**2 < 1 << n
        yield n, t, "powers", bound


if __name__ == "__main__":
    for n, t, method, bound in lifts():
        print(n, t, method, "positive margin", (1 << n)-bound**2)
