"""Generate or verify the cut-chain certificates explained in survey.md."""
import argparse
import csv
from functools import lru_cache
from itertools import groupby
from pathlib import Path
from random import Random

from closing import closing_poly, g_h
from gf2poly import Field


DATA = Path(__file__).with_name("witnesses.csv")
HEADER = ("a", "ell", "r", "residue", "s", "t", "mids", "cycle", "degrees")


@lru_cache(None)
def field(r):
    return Field(r)


def groups():
    """All required combinations, independently of the witness file."""
    for a in range(-31, 32, 2):
        if a == 1:
            continue
        for ell in (2, 3, 4):
            if ell > 2:
                yield from ((a, ell, 7, j) for j in range(7))
            elif a in (3, -1):
                exception = -1 if a == 3 else 1
                for r in (8, 10, 12, 14, 16):
                    for j in range(1, r, 2):
                        if j != exception % r:
                            yield a, ell, r, j
            else:
                r = 10 if a in (-15, -17) else 8
                yield from ((a, ell, r, j) for j in range(1, r, 2))


def degree(a):
    return a if a > 0 else -3*a


def subset_sums(pattern):
    mask = 1
    for d in pattern:
        mask |= mask << d
    return mask


def factor_pattern(F, a, ell, j, s, t, mids):
    c = closing_poly(F, a, j, ell, s, t, mids)
    if not c or len(c)-1 != degree(a):
        return None
    if len(F.pgcd(c, F.pderiv(c))) != 1:
        return None
    pat = F.ddf_degrees(c)
    assert sum(pat) == degree(a)
    return pat


def find_cycle(F, a, s, t):
    """Find a valid return path (s,t) -> (z,w) -> (s,t)."""
    gs, hs = g_h(F, a, s)
    gt, ht = g_h(F, a, t)
    for z in range(2, F.q):
        w = F.div(gs ^ gt ^ F.mul(z, hs), ht)
        if w < 2 or w in (z, z ^ 1):
            continue
        gz, hz = g_h(F, a, z)
        gw, hw = g_h(F, a, w)
        if hz and hw and (gz ^ F.mul(s, hz)) == (gw ^ F.mul(t, hw)):
            return z, w


def search(key, trials=250):
    a, ell, r, j = key
    F = field(r)
    rng = Random(1234 + (a+100)*F.q + j*10 + ell)
    d = degree(a)
    target = (1 << d) | 1
    possible = (1 << (d+1))-1
    has_root = False
    rows = []
    for _ in range(trials):
        s, t, *mids = [rng.randrange(2, F.q) for _ in range(ell)]
        if s in (t, t ^ 1):
            continue
        pat = factor_pattern(F, a, ell, j, s, t, mids)
        if not pat:
            continue
        mask = subset_sums(pat)
        if possible & mask == possible and (has_root or 1 not in pat):
            continue
        cycle = ()
        if ell > 2:
            cycle = find_cycle(F, a, s, t)
            if not cycle:
                continue
        possible &= mask
        has_root |= 1 in pat
        rows.append([*key, s, t, pack(mids), pack(cycle), pack(pat)])
        if possible == target and has_root:
            return rows
    raise RuntimeError(f"No certificate after {trials} trials for {key}")


def pack(values):
    return " ".join(map(str, values))


def generate():
    data = []
    for key in groups():
        data.extend(search(key))
        if key[1:] == (4, 7, 6):
            print("Coefficient", key[0], "completed", flush=True)
    with DATA.open("w", newline="") as fp:
        writer = csv.writer(fp, lineterminator="\n")
        writer.writerow(HEADER)
        writer.writerows(data)


def verify():
    with DATA.open(newline="") as fp:
        rows = csv.reader(fp)
        assert tuple(next(rows)) == HEADER
        grouped = [(key, list(items)) for key, items in
                   groupby(rows, key=lambda row: tuple(map(int, row[:4])))]
    assert [key for key, _ in grouped] == list(groups())
    total = singletons = 0
    for (a, ell, r, j), cases in grouped:
        F = field(r)
        d = degree(a)
        possible = set(range(d+1))
        has_root = False
        for row in cases:
            total += 1
            s, t = map(int, row[4:6])
            mids, cycle, expected = (list(map(int, item.split())) for item in row[6:])
            assert all(2 <= x < F.q for x in [s, t, *mids, *cycle])
            assert t not in (s, s ^ 1)
            assert len(mids) == ell-2
            assert len(cycle) == (0 if ell == 2 else 2)
            if cycle:
                z, w = cycle
                assert z not in (w, w ^ 1)
                for x, y, u, v in [(s, t, z, w), (z, w, s, t)]:
                    gx, hx = g_h(F, a, x)
                    gy, hy = g_h(F, a, y)
                    assert hx and hy
                    assert gx ^ F.mul(u, hx) == gy ^ F.mul(v, hy)
            pat = factor_pattern(F, a, ell, j, s, t, mids)
            assert pat and pat == expected
            singletons += len(pat) == 1
            sums = {0}
            for b in pat:
                sums |= {i+b for i in sums}
            possible &= sums
            has_root |= 1 in pat
        assert possible == {0, d} and has_root, (a, ell, r, j)
    print("Certificate groups", len(grouped), "squarefree specializations", total,
          "irreducible specializations", singletons)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--generate", action="store_true", help="regenerate witnesses before verification")
    if parser.parse_args().generate:
        generate()
    verify()
