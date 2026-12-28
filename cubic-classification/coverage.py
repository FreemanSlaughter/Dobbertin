"""Exact ordered coverage for the 81,919 direct mixed-degree collisions."""
import csv
import gzip
import itertools
import sys


def jobs():
    direct = []
    with open("semiprime_gaps.csv", newline="") as src:
        count = 0
        for row in csv.DictReader(src):
            p, q, n, b, c, rp, rq = map(int, row.values())
            if p*q != n or rp not in (0, 1) or rq not in (0, 1):
                raise ValueError(row)
            if rp and rq:
                count += 1  # checked independently by tensor_check.py
            else:
                direct.append((p, q, b, c))
        if count != 79609 or len(direct) != 57129:
            raise ValueError("unexpected semiprime counts")
    with open("nine_prime_gaps.csv", newline="") as src:
        for row in csv.DictReader(src):
            q, n, b, c, r9, r3q = map(int, row.values())
            if 9*q != n or r9 not in (0, 1) or r3q not in (0, 1):
                raise ValueError(row)
            direct.append((9, q, b, c))
    if len(direct) != 81919 or len(set(direct)) != 81919:
        raise ValueError("unexpected total or duplicate job")
    return sorted(direct, key=lambda r: r[1])


def keys():
    for name, lo, hi, size in (("small", 0, 256, 41480),
                               ("medium", 256, 500, 26704),
                               ("large", 500, 1500, 13735)):
        count = 0
        with gzip.open(name + ".csv.gz", "rb") as src:
            for line in src:
                values = line.split(b",", 4)
                if len(values) != 5:
                    raise ValueError("incomplete row")
                key = tuple(map(int, values[:4]))
                if not lo < key[1] <= hi:
                    raise ValueError((name, key))
                yield key
                count += 1
        if count != size:
            raise ValueError((name, count, size))


if __name__ == "__main__":
    expected = jobs()
    if sys.argv[1:] == ["jobs"]:
        for job in expected:
            print(*job)
    elif not sys.argv[1:]:
        for i, (job, row) in enumerate(itertools.zip_longest(expected, keys()), 1):
            if job != row:
                raise ValueError(("wrong certificate at row", i, job, row))
        print("Exact ordered coverage of all 81,919 direct mixed-degree cases.")
    else:
        sys.exit("Usage: python3 coverage.py [jobs]")

