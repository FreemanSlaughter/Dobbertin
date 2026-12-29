"""Minimize the projective bound over all primitive relations, 2 <= ell < n."""
from pathlib import Path
from math import gcd
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from geometry.flags import STATES, bound, step
from verify import records, output


def lower_bounds(limit):
    # A single diagonal entry of M0^ell is bounded by the trace of
    # any product with ell nonnegative increments.
    matrix = step((1, -1, 0), 0)
    assert all(c > 0 for row in matrix for j, c in row)
    i = STATES.index((1, 1, 1))
    assert dict(matrix[-1])[len(matrix)-1] == 1 and STATES[-1] == (2, 2, 2)
    col = [int(j == i) for j in range(len(matrix))]
    result = [1]
    for _ in range(limit):
        col = [sum(c*col[j] for j, c in row) for row in matrix]
        result.append(col[i])
    return result


def main():
    old = [(int(n), int(t)) for n, t in records("followup/input.csv", "n,t")]
    lower = lower_bounds(max(n for n, _ in old))
    rows = []
    total = evaluated = 0
    for n, t in old:
        candidates = []
        for ell in range(2, n):
            s = min(ell*t % n, -ell*t % n)
            if gcd(ell, s) == 1:
                candidates.append((max(lower[ell], 1 << (6*s)), ell, s))
        total += len(candidates)
        best = None
        for floor, ell, s in sorted(candidates):
            if best and floor > best[0]:
                break
            value = bound(ell, s)
            assert value >= floor
            evaluated += 1
            trial = (value, ell, s)
            if best is None or trial < best:
                best = trial
        value, ell, s = best
        # A non-minimal absolute residue is at least n/2.
        assert (value-4)**2 * (1 << n) >= ((1 << n)-1)**2 and value < 1 << (3*n)
        k = min(pow(t, -1, n), pow(-t, -1, n))
        rows.append((n, t, ell, s, value, k))
    print(len(rows), "minima,", total, "primitive least residues,", evaluated, "evaluations")
    print(sum(10 <= r[-1] <= 15 for r in rows), "with 10 <= k <= 15")
    output("followup/relations.csv", "n,t,ell,s,bound,k", rows, "--write" in sys.argv)


if __name__ == "__main__":
    main()
