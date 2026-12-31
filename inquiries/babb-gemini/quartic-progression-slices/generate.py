"""Generate the moment table with forward cost and row-subset recursion."""

import csv
import sys
from functools import cache
from itertools import combinations
from math import factorial, prod

if not __debug__:
    raise SystemExit("Run without -O.")

N, S, R = 9, 4, 2
ALL = (1 << N) - 1


def matrix(trim):
    W = [[0] * N for _ in range(N)]
    for i in range(N):
        for j in range(i, i + 4):
            W[i][j % N] = 2 ** (j*S//N - i*S//N)
    if trim:
        W[R][R] = 0
    return W


W, U = matrix(False), matrix(True)
B = [v//2 for v in U[R]]
G = [w + [u[R]] for w, u in zip(W, U)]


@cache
def det(i, j):
    if not i:
        return 1
    a = i[0]
    return sum((-1)**k * G[a][b] * det(i[1:], j[:k]+j[k+1:])
               for k, b in enumerate(j) if G[a][b])


def bits(seq):
    return sum(1 << i for i in seq)


def chambers():
    for m in range(N+1):
        for i in combinations(range(N), m):
            I = bits(i)
            for j in combinations(range(N+1), m):
                D = det(i, j)
                if not D:
                    continue
                pos = 0
                for a, z in enumerate(j):
                    for b in range(m):
                        h = det(i[:b]+i[b+1:], j[:a]+j[a+1:])
                        if h:
                            if (-1)**(a+b)*h*D > 0:
                                pos |= 1 << z
                            break
                    else:
                        raise AssertionError
                high = 0
                for r in range(N):
                    if r in i:
                        continue
                    sign = 1
                    for a, h in enumerate(i):
                        if h > r:
                            break
                        val = det(i[:a]+(r,)+i[a+1:], j)
                        if val:
                            sign = -val*D
                            break
                    if sign > 0:
                        high |= 1 << r
                yield I, high, bits(j)^pos, pos, abs(D)


def subsets(mask):
    s = mask
    while s:
        yield s
        s = (s-1) & mask


def evaluator(W, minus):
    coeff = []
    for row in W+[B]:
        z = []
        for subset in subsets(bits(j for j, v in enumerate(row) if v)):
            k = subset.bit_count()
            c = factorial(k) * prod(v for j, v in enumerate(row) if subset >> j & 1)
            z.append((subset, c))
        coeff.append(z)

    @cache
    def cost(live, required, available):
        if required.bit_count() > available.bit_count():
            return 0
        if not live:
            return (-int(minus)) ** available.bit_count()
        r = live.bit_length() - 1
        rest = live ^ (1 << r)
        needed = required & rest
        value = 0 if needed != required else cost(rest, needed, available)
        for cols, weight in coeff[r]:
            if not (cols & ~available):
                value += weight * cost(rest, needed, available ^ cols)
        return value

    def evaluate(I, L, excluded):
        a = cost(I|L, L, ALL ^ excluded)
        b = cost(I|L|1 << N, L|1 << N, ALL ^ excluded)
        return a, b

    return evaluate


def choices(columns):
    extra = (columns >> N) & 1
    if columns >> R & 1:
        if not extra:
            yield 0, columns
    elif extra:
        yield 1, (columns & ALL) | 1 << R
    else:
        yield 0, columns
        yield 1, columns


def table():
    plus = [evaluator(u, False) for u in [W, U]]
    minus = [evaluator(u, True) for u in [W, U]]
    ans = [[0]*4 for _ in range(4)]
    count = 0
    for I, high, X, Y, D in chambers():
        count += 1
        for tx, xx in choices(X):
            A = plus[tx](I, high, xx)
            if not any(A):
                continue
            for ty, yy in choices(Y):
                C = minus[ty](I, ALL ^ high ^ I, yy)
                for i in range(4):
                    ans[tx+2*ty][i] += D*A[i&1]*C[i>>1]
    assert count == 30880
    return ans


def main():
    out = csv.writer(sys.stdout, lineterminator="\n")
    out.writerow(["shortened", "none", "X", "Y", "XY"])
    for name, row in zip(["none", "X", "Y", "XY"], table()):
        out.writerow([name]+row)


if __name__ == "__main__":
    main()
