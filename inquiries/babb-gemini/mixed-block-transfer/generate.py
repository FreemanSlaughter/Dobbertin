#!/usr/bin/env python3
"""Backward integer traversal for the local sign comparisons."""
from csv import writer
from gzip import GzipFile
from io import StringIO
from pathlib import Path
from sys import setrecursionlimit

LIMIT = 2047
setrecursionlimit(20000)


def grid(q):
    """Enumerate in increasing D, C and j, cutting at the first negative E."""
    for d in range(3, LIMIT+1, 2):
        for c in range(d+(-d % q), 2*d, q):
            j = 1
            x, y = d, c
            while y < q*x:
                e = q*d*x-c*y
                if abs(e) <= q*x:
                    yield c, d, j, e
                if e < 0:
                    break
                x *= d
                y *= c
                j += 1


def records(q, c, d, j, e, eps):
    """An incoming weight at i determines a_{i-1} modulo D."""
    m = d**j
    size = [m]
    for _ in range(j):
        size.append((size[-1]//d)*c)
    size.append(q*m)
    step = [b-a for a, b in zip(size, size[1:])]
    kappa = c & -c
    path = []

    def extend(i, n, a, available, closing):
        start = kappa-1 if a < 0 else int(bool(a & ~(eps*n-1)))
        for t in range(start, available//size[i]+1):
            b = available-size[i]*t
            v = c*n+a-t
            path.append((n, a, t))
            if i:
                for h in range((v+1) % d-1, b//step[i-1]+1, d):
                    yield from extend(i-1, (v-h)//d, h, b-step[i-1]*h, closing)
            elif v == closing:
                assert b == 0
                yield tuple(reversed(path))
            path.pop()

    for k in range(1, 1+q*m//abs(e)):
        n = k if e > 0 else -k
        b = q*m-n*e
        for a in range(-1, b//step[-1]+1):
            if a >= 0 and b < size[j] and a & ~(eps*n-1):
                continue
            yield from extend(j, n, a, b-step[j]*a, q*(d*n+a-1))


def data(q, c, d, j, e):
    row = [q, c, d, j, 1 if e > 0 else -1, q*d**j//abs(e)]
    if q == 2 and j == 1 and abs(e) == 2:
        return row + ["P", "-"]
    for eps in (1, -1):
        if eps < 0 and (j == 1 or (q == 4 and j % 2)):
            row.append("-")
            continue
        solutions = list(records(q, c, d, j, e, eps))
        if (q, c, d, j) == (4, 8, 5, 2):
            assert len(solutions) == 8
            for rec in solutions:
                print("exception", eps, rec)
        else:
            standard = tuple([(0, 0, 0)]*j+[(-1, d+1, 0)])
            assert solutions == ([standard] if eps > 0 and c == d+1 and e < 0 else [])
        row.append(len(solutions))
    return row


def main():
    text = StringIO()
    out = writer(text, lineterminator="\n")
    out.writerow("q,C,D,j,sign,depth,forward,reverse".split(","))
    for q in (2, 4):
        for c, d, j, e in grid(q):
            out.writerow(data(q, c, d, j, e))
        print("Completed q =", q, flush=True)
    # An explicit GzipFile avoids variations in the OS field of the header.
    with Path("records.csv.gz").open("wb") as stream:
        with GzipFile(filename="", mode="wb", fileobj=stream, mtime=0) as gz:
            gz.write(text.getvalue().encode("ascii"))


if __name__ == "__main__":
    main()
