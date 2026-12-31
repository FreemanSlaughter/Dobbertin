"""Verify both power replacements and the degree-97 volume certificate.

The reverse cost, determinant construction and transfer functions below
adapt ../quartic-vertical/verify.py to extra columns and two length matrices.
"""

import csv
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, prod
from pathlib import Path

if not __debug__:
    raise SystemExit("Run without -O.")

HERE = Path(__file__).resolve().parent
R = 2
L, S = 9, 4
N, T = 97, 22
EXPECTED = 387692311118271


def check_input():
    assert L >= 4 and N > L and gcd(L, S) == gcd(N, 3*S*L) == 1
    assert L*T % N == S
    assert len({i*T % N for i in range(4)}) == 4
    perm = [(i*S) % L for i in range(L)]
    assert sorted(perm) == list(range(L))
    W = [[0]*L for _ in range(L)]
    for i, p in enumerate(perm):
        for k in range(4):
            e, j = divmod(p + S*k, L)
            W[i][perm.index(j)] = 2**e
    assert W[R] == [0, 0, 1, 2, 2, 4, 0, 0, 0]
    U = [row.copy() for row in W]
    U[R][R] = 0
    B = [v//2 for v in U[R]]
    assert [2*b for b in B] == U[R]
    return W, U, B


def check_slices():
    # Verify the two loss integrals on D(b)=b^j.  The extra side
    # contributes at most three powers of the box parameter.
    for d in (2, 4, 8, 16):
        for j in range(4):
            m = factorial(j)
            at_zero = int(not j)
            loss1 = d*d*sum(
                comb(j, k)*F(factorial(k), (d+1)**(k+1))
                *F(factorial(j-k), d**(j-k+1)) for k in range(j+1)
            )
            loss2 = d*d*F(m, (d+1)**(j+1)) - d*at_zero
            assert F(m, d**j) - loss1 - loss2 == (
                at_zero - (d-1)*(F(m, d**j)-at_zero)
            )

def minors(rows):
    # Append the largest row, extending every existing nonzero determinant.
    # The keys of the dictionary for row mask r are the column masks.
    size = len(rows)
    tables = [{0: 1}]
    for mask in range(1, 1 << size):
        i = mask.bit_length() - 1
        new = {}
        previous = tables[mask ^ (1 << i)]
        for j, v in enumerate(rows[i]):
            if not v:
                continue
            b = 1 << j
            for cols, d in previous.items():
                if not (cols & b):
                    sign = -1 if (cols >> (j + 1)).bit_count() & 1 else 1
                    new[cols | b] = new.get(cols | b, 0) + sign * d * v
        tables.append({c: d for c, d in new.items() if d})
    return tables


def chambers(tables):
    # The augmented determinant has the cost in its last column.
    # Its sign comes from the last nonzero cofactor, since the last
    # row has the largest cost in the reverse lexicographic order.
    full = len(tables) - 1

    @cache
    def aug(rows, cols):
        sign = 1
        remaining = rows
        while remaining:
            b = 1 << (remaining.bit_length() - 1)
            det = tables[rows ^ b].get(cols)
            if det:
                return sign if det > 0 else -sign
            remaining ^= b
            sign = -sign
        raise ArithmeticError("augmented determinant vanishes")

    for rows, table in enumerate(tables):
        for cols, det in table.items():
            pos = 0
            pending = cols
            sign = 1 if det > 0 else -1
            while pending:
                j = 1 << (pending.bit_length() - 1)
                if sign == aug(rows, cols ^ j):
                    pos |= j
                sign = -sign
                pending ^= j
            high = 0
            waiting = full ^ rows
            while waiting:
                j = waiting.bit_length() - 1
                b = 1 << j
                order = (rows >> (j + 1)).bit_count()
                if (aug(rows | b, cols) > 0) ^ (order & 1) ^ (det < 0):
                    high |= b
                waiting ^= b
            yield rows, cols, high, pos, abs(det)
    aug.cache_clear()


def transfers(rows):
    size = len(rows)
    output = []
    for i, row in enumerate(rows):
        entries = {}
        weights = [row[(i + k) % size] for k in range(4)]
        for selected in range(16):
            factor = factorial(selected.bit_count()) * prod(
                w for k, w in enumerate(weights) if selected >> k & 1
            )
            for mask in range(8):
                if mask & selected:
                    continue
                combined = mask | selected
                dest = combined >> 1
                for rowtype in (1, 2 if selected else 0):
                    for coltype in (1, 2 if combined & 1 else 0):
                        key = rowtype, coltype
                        value = -factor if coltype == 1 and not combined & 1 else factor
                        entries.setdefault(key, []).append((mask, dest, value))
        output.append(entries)
    return output


def moments(rows):
    size = len(rows)
    forward = transfers(rows)
    middle = size // 2

    @cache
    def segment(start, stop, free, allowed, present, mode):
        if stop == start:
            return tuple(int(i == j) for i in range(8) for j in range(8))
        u = 1 if free & 1 else 2 * (allowed & 1)
        v = mode if present & 1 else 0
        suffix = segment(
            start + 1, stop, free >> 1, allowed >> 1, present >> 1, mode
        )
        matrix = [0] * 64
        for a, b, weight in forward[start][u, v]:
            for k in range(8):
                matrix[8 * a + k] += weight * suffix[8 * b + k]
        return tuple(matrix)

    @cache
    def transposed(free, allowed, present, mode):
        right = segment(middle, size, free, allowed, present, mode)
        return tuple(right[8 * j + i] for i in range(8) for j in range(8))

    mask = (1 << middle) - 1

    def evaluate(I, S, P, mode):
        left = segment(0, middle, I & mask, S & mask, P & mask, mode)
        right = transposed(I >> middle, S >> middle, P >> middle, mode)
        return sum(a * b for a, b in zip(left, right))

    def release():
        transposed.cache_clear()
        segment.cache_clear()

    return evaluate, release


def straightforward(rows, I, S, P, mode):
    # Direct multiplication of the linear polynomials, independent
    # of the transfer evaluation. Integrate monomials as they grow.
    live = I | S
    terms = {0: 1}
    for j in range(len(rows)):
        if not (P >> j & 1):
            continue
        new = {}
        for key, count in terms.items():
            if mode == 1:
                new[key] = new.get(key, 0) - count
            for i, row in enumerate(rows):
                if row[j] and live >> i & 1:
                    raised = key + (1 << (4 * i))
                    m = (raised >> (4 * i)) & 15
                    new[raised] = new.get(raised, 0) + count * m * row[j]
        terms = new
    return sum(
        v
        for key, v in terms.items()
        if all(not (S >> i & 1) or (key >> (4 * i)) & 15 for i in range(len(rows)))
    )


def independent(W, U, B):
    full = (1 << L)-1
    changed = 1 << R
    new = 1 << L
    ext = [w+[u[R]] for w, u in zip(W, U)]
    assert all(all(a == b for j, (a, b) in enumerate(zip(w,u)) if j != R)
               for w, u in zip(W,U))
    (cw, rw), (cu, ru) = moments(W), moments(U)
    sub = []
    support = [j for j, b in enumerate(B) if b]
    for i in range(len(support)+1):
        for J in combinations(support, i):
            sub.append((sum(1 << j for j in J), factorial(i)*prod(B[j] for j in J)))

    @cache
    def factor(I, required, present, shorten, mode):
        values = [0, 0]
        evaluate = cu if shorten else cw
        for mask, m in sub:
            if mask & ~present:
                continue
            v = evaluate(I, required, present ^ mask, mode)
            values[bool(mask)] += m*v
        return values

    counts = [0]*4
    values = [[0]*4 for _ in range(4)]
    c = 0
    for I, J, upper, pos, D in chambers(minors(ext)):
        c += 1
        neg = J ^ pos
        lower = full ^ I ^ upper
        for k in range(4):
            tx, ty = bool(k&1), bool(k&2)
            if neg & (changed if tx else new):
                continue
            if pos & (changed if ty else new):
                continue
            counts[k] += 1
            xx = neg & full | (changed if new & neg else 0)
            yy = pos & full | (changed if new & pos else 0)
            a, b = factor(I, upper, full ^ xx, tx, 2)
            d, e = factor(I, lower, full ^ yy, ty, 1)
            if c % 997 == 1:
                for shortened, mode, Jside, active, value in (
                        (tx, 2, xx, upper, a), (ty, 1, yy, lower, d)):
                    assert value == straightforward(
                        U if shortened else W, I, active, full ^ Jside, mode
                    )
            for j, z in enumerate([a*d, b*d, a*e, b*e]):
                values[k][j] += D*z
    rw()
    ru()
    factor.cache_clear()
    print(f"{c:,} nonzero augmented minors, admissible counts {counts}")
    assert c == 30880 and counts[0] == 19109
    return values


def main():
    check_slices()
    table = independent(*check_input())
    with (HERE / "moments.csv").open() as data:
        rows = list(csv.reader(data))
    assert rows[0] == ["shortened", "none", "X", "Y", "XY"]
    assert [row[0] for row in rows[1:]] == rows[0][1:]
    assert [list(map(int, row[1:])) for row in rows[1:]] == table
    b = sum((-1)**((a^e).bit_count()) * table[a][e]
            for e in range(4) for a in range(4) if (e&a) == a)
    assert b == EXPECTED and 0 < b*b < 2**N < table[0][0]**2
    print(f"Verified all 16 entries and B={b}, B^2 < 2^{N}.")
    print(f"The progression with step {T} in degree {N} fails APN.")


if __name__ == "__main__":
    main()
