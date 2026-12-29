"""Integral certificates for maximal 2-adic Walsh divisibility.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from itertools import product
from collections import defaultdict, deque


def graph(ell, p, q):
    """P and Q are lists of nonnegative coefficients in increasing order."""
    h = sum(p) + sum(q)
    n1, n2 = 1 << (len(p) - 1), 1 << (len(q) - 1)
    verts = list(product(range(n1), range(n2), product(range(1, h), repeat=ell)))
    index = {v: i for i, v in enumerate(verts)}
    arcs = [[] for _ in verts]
    for i, (x, y, c) in enumerate(verts):
        s = c[0] + sum(t * (x >> j & 1) for j, t in enumerate(p[1:]))
        s += sum(t * (y >> j & 1) for j, t in enumerate(q[1:]))
        for a, b in product(range(2), repeat=2):
            v = s + a * p[0] + b * q[0]
            if v % 2:
                continue
            dest = ((2 * x + a) % n1, (2 * y + b) % n2, (*c[1:], v // 2))
            if dest in index:
                arcs[i].append((index[dest], 2 * (a + b) - 1))
    return arcs


def components(arcs):
    """Strong components via two DFS passes."""
    rev = [[] for _ in arcs]
    for i, row in enumerate(arcs):
        for j, _ in row:
            rev[j].append((i, 0))

    def explore(g, order):
        seen = set()
        for i in order:
            if i in seen:
                continue
            group = []
            stack = [i]
            while stack:
                x = stack.pop()
                if x < 0:
                    group.append(~x)
                elif x not in seen:
                    seen.add(x)
                    stack.append(~x)
                    stack.extend(y for y, _ in g[x])
            yield group

    finish = [x for group in explore(arcs, range(len(arcs))) for x in group]
    return list(explore(rev, reversed(finish)))


def reweight(arcs, group):
    """Drop bipartite components, then certify no negative cycle."""
    rows = {i: [(j, w) for j, w in arcs[i] if j in group] for i in group}
    start = next(iter(group))
    todo = deque([start])
    color = {start: 0}
    while todo:
        i = todo.popleft()
        for j, _ in rows[i]:
            if j not in color:
                color[j] = 1 - color[i]
                todo.append(j)
    assert len(color) == len(group)
    if all(color[i] != color[j] for i in rows for j, _ in rows[i]):
        return None
    h = {i: 0 for i in group}
    for _ in group:
        new = h.copy()
        for i, row in rows.items():
            for j, w in row:
                new[j] = min(new[j], h[i] + w)
        if new == h:
            break
        h = new
    g = {i: [(j, h[i] + w - h[j]) for j, w in row] for i, row in rows.items()}
    assert min(w for row in g.values() for j, w in row) >= 0
    return g


def trace(g, limit):
    """Compute tr(T1 T0^(2j)) over the integers."""
    v = {(i, j): 0 for i, row in g.items() for j, w in row if w == 1}
    for i, row in g.items():
        for j, w in row:
            if w == 1:
                v[i, j] += 1
    zero = {i: [j for j, w in row if not w] for i, row in g.items()}
    seq = []
    for _ in range(limit):
        seq.append(sum(c for (i, j), c in v.items() if i == j))
        for __ in range(2):
            z = defaultdict(int)
            for (i, j), c in v.items():
                for k in zero[j]:
                    z[i, k] += c
            v = z
    return seq


def test(ell, p, q):
    a = graph(ell, p, q)
    groups = components(a)
    g = {}
    for comp in groups:
        rows = reweight(a, set(comp))
        if rows:
            g.update(rows)
    seq = trace(g, len(g) + 10)
    print(ell, p, q, len(a), len(groups), len(g), sum(map(len, g.values())))
    return seq, len(g)


def check():
    # For a sequence represented by a matrix of size m, m consecutive
    # zero values of a given homogeneous recurrence residue suffice.
    for ell, p, q in [(2, (4, 3), (1,)), (4, (1, 0, 1, 1), (3,))]:
        s, m = test(ell, p, q)
        assert s[1:3] == [0, 1]
        assert all(s[j] == s[j - 1] + s[j - 2] for j in range(3, 3 + m))

    s, m = test(1, (13,), (3,))
    assert s[1:3] == [0, 1]
    def error(j):
        return s[j] - s[j - 1] - s[j - 2]
    assert [error(j) for j in range(3, 9)] == [0, 0, 2, 0, -2, 0]
    assert all(error(j) == error(j + 6) for j in range(3, 3 + m))

    s, m = test(4, (1, 1, 0, 1), (3,))
    assert s[1:4] == [1, 1, 3]
    assert all(s[j + 3] - 2*s[j + 1] == s[j + 2] - 2*s[j] for j in range(1, 1 + m))

    s, m = test(2, (6, 1), (1,))
    assert s[1:10] == [1, 1, 1, 3, 3, 7, 7, 13, 13]
    def offset(j):
        return s[j] - sum(s[j - 2*i] for i in range(1, 5))
    assert offset(9) == 1
    assert all(offset(j + 1) == offset(j) for j in range(9, 9 + m))
    print("All five carry certificates checked.")


if __name__ == "__main__":
    check()
