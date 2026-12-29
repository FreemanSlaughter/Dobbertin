"""Exact binary checks of the return graph in the exceptional lines proof.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import combinations, product
from math import gcd

if not __debug__:
    raise SystemExit("Enable assertions.")


def graph(ell, steps):
    # Repeating the smallest step gives a return by time ell * min(steps).
    hits = {0}
    for length in range(1, ell*min(steps)+1):
        if any(length-step in hits for step in steps):
            hits.add(length)
            if length % ell == 0:
                break
    assert length in hits and length % ell == 0
    times = sorted(t for t in hits if length-t in hits)
    assert len(set(t % ell for t in times[:-1])) == len(times)-1
    rows = tuple(sum(1 << j for j, b in enumerate(times)
                     if j > i and b-a in steps)
                 for i, a in enumerate(times))
    return times, rows


def invertible(rows):
    basis = {}
    for row in rows:
        while row:
            pivot = row.bit_length()
            if pivot not in basis:
                basis[pivot] = row
                break
            row ^= basis[pivot]
        else:
            return False
    return True


def coefficient_survives(rows):
    # For the bordered determinant, enumerate complementary pairs of
    # square binary minors containing the source and terminal.
    n = len(rows)-2
    together = [r | ((1 << i) if i else 0) for i, r in enumerate(rows[:-1])]
    terminal = 1 << (n+1)
    interior = terminal-2
    def nonzero(r, c):
        return invertible((t & (terminal | c))
                          for i, t in enumerate(together)
                          if i == 0 or r & (1 << i))
    masks = [[sum(1 << i for i in subset)
              for subset in combinations(range(1, n+1), k)]
             for k in range(n+1)]
    for k in range(n//2 + 1):
        for r, c in product(masks[k], repeat=2):
            if nonzero(r, c) and nonzero(r ^ interior, c ^ interior):
                return True
    return False


def mandatory(rows):
    for omit in range(1, len(rows)-1):
        reachable = 1
        for i, row in enumerate(rows):
            if i != omit and reachable & (1 << i):
                reachable |= row
        if not reachable & (1 << (len(rows)-1)):
            return True
    return False


def path_parities(rows):
    # Build adjacency of the transformed graph from odd path counts.
    out = [0]*len(rows)
    for i in reversed(range(len(rows))):
        out[i] = rows[i]
        for j in range(i+1,len(rows)):
            if rows[i] & (1 << j):
                out[i] ^= out[j]
    return tuple(out)


def test(ell):
    seen = {}
    counts = [0]*4
    for entries in product(*[(0, j, j+ell) for j in range(1,ell+1)]):
        steps = tuple(j for j in entries if j)
        if not steps:
            continue
        times, rows = graph(ell, steps)
        if rows not in seen:
            dual = path_parities(rows)
            assert path_parities(dual) == rows
            original_cut, dual_cut = mandatory(rows), mandatory(dual)
            full_rank = coefficient_survives(rows)
            assert full_rank == (not original_cut and not dual_cut)
            seen[rows] = (full_rank, original_cut, dual_cut)
        full_rank, original_cut, dual_cut = seen[rows]
        if not full_rank:
            subgroup = gcd(ell, *times)
            assert {t % ell for t in times} == set(range(0,ell,subgroup))
        counts[int(original_cut)+2*int(dual_cut)] += 1
    assert sum(counts) == 3**ell-1
    print(ell,len(seen),sum(counts),*counts)


if __name__ == "__main__":
    print("ell graphs patterns independent deletion_only dual_only both")
    for ell in range(3,10):
        test(ell)
    # Disjoint interiors need not guarantee independent transfer.
    for ell in range(3,10):
        _, complete = graph(ell, tuple(range(1,ell+1)))
        assert not mandatory(complete)
        assert not coefficient_survives(complete)
