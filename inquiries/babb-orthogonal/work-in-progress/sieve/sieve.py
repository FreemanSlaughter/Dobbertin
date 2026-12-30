"""Exhaustive strict two-sided weight sieve. Standalone standard library."""
from argparse import ArgumentParser
from concurrent.futures import ProcessPoolExecutor, as_completed
from math import gcd
from time import monotonic
import sys
from functools import lru_cache
from array import array
from itertools import combinations
from math import comb

if not __debug__:
    raise SystemExit("Keep assertions enabled.")


# Prime-degree helpers shared with the review branch at 3390aef.
def low(x, n):
    M = (1 << n) - 1
    return min((x << t) % M for t in range(n))


def seed_prefixes(b):
    """All surviving b-bit prefixes, with length of the repeated word."""
    def visit(v, length, p):
        if length == b:
            yield v, p
            return
        bit = (v >> (p - 1)) & 1
        yield from visit(2*v + bit, length + 1, p)
        if not bit:
            yield from visit(2*v + 1, length + 1, length + 1)
    yield from visit(0, 1, 1)


def extend(v, p, length, n):
    """Continue by the current periodic word up to length n."""
    v <<= n - length
    while p < n:
        v |= v >> p
        p *= 2
    return v


@lru_cache(maxsize=None)
def masks(n, cutoff):
    """One representative for each orbit, by direct subset generation."""
    assert 1 <= cutoff < n
    M = (1 << n) - 1
    buckets = []
    for r in range(1, cutoff+1):
        # The wrap gap must be maximal in a least rotation.
        top = n - ((n+r-1)//r)
        a = array("Q")
        for bits in combinations(range(top, 0, -1), r-1):
            x = 1
            for i in bits:
                x |= 1 << i
            # An even candidate rotation has a still smaller right rotation.
            if all((x << (n-i)) % M >= x for i in bits):
                a.append(x)
        assert len(a) * n == comb(n, r)
        buckets.append(a)
    return buckets


@lru_cache(maxsize=None)
def first_tests(n):
    return [(j, n//2+1+r) for r, B in enumerate(masks(n, 4), 1) for j in B]


def block(args):
    n, b, prefix, p = args
    stop = (prefix + 1) << (n-b)
    M = (1 << n) - 1
    d = extend(prefix, p, b, n)
    limit = n//2 + 1
    tests = first_tests(n)[1:]
    passed = []
    total = 0
    while d < stop:
        if not d & 1:
            d += 1
            total += 1
            if d.bit_count() <= limit:
                for j, threshold in tests:
                    if (j*d % M).bit_count() >= threshold:
                        break
                else:
                    if gcd(d, M) == 1:
                        passed.append(d)
        d += 1
        p = n + 1 - (d & -d).bit_length()
        if p <= b:
            break
        while p < n:
            d |= d >> p
            p *= 2
    return total, passed


def full(n, jobs):
    start = last = monotonic()
    M = (1 << n)-1
    assert first_tests(n)[0] == (1, n//2+2)
    b = min(15, n-1)
    tasks = [(n, b, v, p) for v, p in seed_prefixes(b)]
    total, one = 0, set()
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        todo = [pool.submit(block, t) for t in tasks]
        for task in as_completed(todo):
            count, part = task.result()
            total += count
            assert not one.intersection(part)
            one.update(part)
            now = monotonic()
            if now-last > 120:
                print(n, total, f'{total*n/(M-1):.2%}', f'{now-start:.1f}s', file=sys.stderr, flush=True)
                last = now
    assert total*n == M-1
    assert all(0 < d < M and d == low(d, n) for d in one)
    both = sorted(d for d in one if low(pow(d, -1, M), n) in one)
    print(n, total, len(one), len(both), sep=',')
    print(*both, sep='\n')
    print(f'{n} in {monotonic()-start:.2f}s', file=sys.stderr)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("n", type=int, choices=(19, 23, 29, 31, 37, 41, 43, 47, 53))
    cli.add_argument("--jobs", type=int, default=4)
    args = cli.parse_args()
    full(args.n, args.jobs)
