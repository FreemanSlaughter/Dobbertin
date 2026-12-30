"""Check the recorded data. No C++ compiler or prior branch is needed."""
import argparse
import csv
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import comb, gcd
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit("Run with assertions enabled")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "probes"))
sys.path.insert(0, str(HERE / "trace"))
from probes import check_probes
from arithmetic import check
from fields import derivative, inputs, mul, power
from traceword import component_masks, monomials, parity, state_box

DEGREES = tuple(range(19, 44, 2))


def rows(name, header):
    with (HERE / "sieve" / name).open(newline="") as stream:
        reader = csv.reader(stream)
        assert next(reader) == header.split(",")
        yield from reader


def rotate_minimum(d, n):
    return min((d << i) % ((1 << n) - 1) for i in range(n))


@cache
def primitive_words(n):
    return (1 << n) - sum(primitive_words(i) for i in range(1, n) if n % i == 0)


def masks(n):
    """Every mask of weight at most four, up to rotation, including short orbits."""
    M = (1 << n) - 1
    for r in range(1, 5):
        total = 0
        for s in combinations(range(1, n), r - 1):
            j = 1 + sum(1 << i for i in s)
            # A least rotation must be odd. Check all rotations ending at a one.
            if any((j << (n - i)) % M < j for i in s):
                continue
            total += next(i for i in range(1, n + 1) if (j << i) % M == j)
            yield j, n // 2 + r
        assert total == comb(n, r)


def comparison(n):
    M, k, u = (1 << n) - 1, n // 2, n // 4
    gold = [(1 << i) + 1 for i in range(k + 1)]
    model = {rotate_minimum(x * pow(y, -1, M), n) for x in gold for y in gold}
    for x in ((1 << k) + 3, (1 << k) + (1 << pow(-4, -1, n)) - 1,
              13 * pow(3, -1, M), (3 << (k - 1)) - 1,
              (1 << (2*u + 1)) - (1 << (u + 1)) + 1):
        model.update([rotate_minimum(x, n), rotate_minimum(pow(x, -1, M), n)])
    return model


def check_sieve(replays):
    saved = {n: [] for n in DEGREES}
    for n, d in rows("survivors.csv", "n,d"):
        saved[int(n)].append(int(d))
    extra = set()
    counts = list(rows("counts.csv", "n,primitive,one_side,both_sides,sha256"))
    assert tuple(int(row[0]) for row in counts) == DEGREES
    for row in counts:
        n, necklaces, one, both = map(int, row[:4])
        M = (1 << n) - 1
        assert primitive_words(n) == n * necklaces
        assert necklaces >= one >= both == len(saved[n])
        group = set(saved[n])
        assert sorted(group) == saved[n]
        model = comparison(n)
        assert model <= group
        extra.update((n, d) for d in group - model)
        tests = list(masks(n))
        for d in group:
            assert 0 < d < M and gcd(d, M) == 1 and d == rotate_minimum(d, n)
            assert rotate_minimum(pow(d, -1, M), n) in group
            for j, threshold in tests:
                assert (d*j % M).bit_count() <= threshold, (n, d, j)
        raw = ("\n".join([",".join(row[:4]), *map(str, saved[n])]) + "\n").encode("ascii")
        assert sha256(raw).hexdigest() == row[4]
        for replay in replays:
            assert (replay / f"{n}.txt").read_bytes() == raw, (n, replay)
    exclusions = set()
    for row in rows("exclusions.csv", "n,d,j,minus_dj_mod_M,cost"):
        n, d, j, z, cost = map(int, row)
        M = (1 << n) - 1
        assert 0 < j < M and z == (-d*j) % M
        assert cost == j.bit_count() + z.bit_count() <= n // 2
        assert (n, d) not in exclusions
        exclusions.add((n, d))
    assert extra == exclusions and len(extra) == 4
    assert sum(map(len, saved.values())) == 3419
    print("Checked 3,419 recorded survivors, all short-mask orbits and four exclusions.")
    if replays:
        print("All 13 raw outputs match in each supplied replay directory.")
    else:
        print("The default check does not enumerate omitted candidates or verify one-sided totals.")


def check_prototype():
    assert parity([1, 2, 2, 3, 1]) == {3}
    assert not monomials((2,), (1,), 1)
    assert monomials((0,), (2,), 1) == {frozenset([(0,), (2,)]), frozenset([(0,), (1,)])}
    assert list(state_box([(-1, 2), (1, 3)], 1, 2)) == [range(3, 9), range(1, 6)]
    # Exhaust all directed graphs on three labelled vertices including loops.
    for bits in range(1 << 9):
        graph = [[v for v in range(3) if bits >> (3*u + v) & 1] for u in range(3)]
        reach = [{u, *graph[u]} for u in range(3)]
        for mid in range(3):
            for row in reach:
                if mid in row:
                    row.update(reach[mid])
        want = [sum(1 << v for v in reach[u] if u in reach[v]) for u in range(3)]
        assert component_masks(graph) == want
    assert sum(check(n, f) for n, f in [(2, 7), (3, 11), (4, 19), (5, 37)]) == 289
    print("Checked prototype helpers and 289 independent small-field indicator comparisons.")


def check_moments(replay):
    with (HERE / "trace" / "moments.csv").open(newline="") as f:
        reader = csv.reader(f)
        assert next(reader) == ["n", "polynomial", "d", "weight_123", "weight_136", "nonzero_terms"]
        data = [tuple(map(int, row)) for row in reader]
    assert [row[:3] for row in data] == list(inputs())
    assert [row[0] for row in data] == [n for n in range(2, 29) if n % 3]
    for n, polynomial, d, t1, t2, count in data:
        q = 1 << n
        assert 0 <= count <= q//2-1 and t1 in (0, 1) and t2 in (0, 1)
        if n > 13:
            continue
        # Use direct field powers, without the program's Frobenius tables.
        entries, sums = [], {}
        for x in range(2, q, 2):
            b = derivative(x, d, polynomial)
            h = mul(x, x ^ 1, polynomial)
            sums[b] = sums.get(b, 0) ^ h
            entries.append((x, b, h))
        first = second = nonzero = 0
        for x, b, h in entries:
            L = sums[b] ^ h
            nonzero += int(L != 0)
            for z in (x, x ^ 1):
                a = power(z, q - 2, polynomial)
                first ^= mul(L, mul(power(a, 6, polynomial), power(z ^ 1, 3, polynomial), polynomial), polynomial)
                second ^= mul(L, mul(power(a, 10, polynomial), power(z ^ 1, 6, polynomial), polynomial), polynomial)
        assert (first, second, nonzero) == (t1, t2, count)
    print("Checked all 18 field inputs and recomputed the two sums through degree 13.")
    if replay:
        assert [tuple(map(int, row.split())) for row in replay.read_text().splitlines()] == [
            (n, t1, t2, count) for n, _, _, t1, t2, count in data]
        print("The full 18-row direct replay agrees with moments.csv.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compare", type=Path, action="append", default=[],
                        help="directory of raw census files 19.txt through 43.txt, odd degrees only")
    parser.add_argument("--moments", type=Path, help="raw output from trace/direct.cpp")
    options = parser.parse_args()
    check_sieve(options.compare)
    check_moments(options.moments)
    check_probes()
    check_prototype()
