"""Incomplete trace-word prototype. No matrix product or decision routine yet.

Supply P,Q as integer coefficient tuples of the same positive length ell.
The size can grow rapidly with the order and coefficients. See cfsg-cosets/carries.py in the companion review branch
for a specialized certificate using just two weights instead of all words.
"""
from itertools import product
from math import gcd, isqrt

if not __debug__:
    raise SystemExit("Run with assertions enabled.")


def parity(items):
    result = set()
    for x in items:
        result.symmetric_difference_update((x,))
    return frozenset(result)


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def indices(x):
    while x:
        z = x & -x
        yield z.bit_length()-1
        x ^= z


def monomials(P, Q, m):
    """Summands A of C_m = sum A^M, represented as exponent vectors."""
    ell = len(P)
    assert ell == len(Q) and ell > 0 and 1 <= m <= 3
    origin = (0,)*(ell*m)
    unit = frozenset([origin])
    one = (1,)+(0,)*(ell-1)

    def mon(c, i):
        return (0,)*(i*ell)+c+(0,)*((m-i-1)*ell)

    def poly(c):
        return parity([origin]+[mon(c, i) for i in range(m)])

    if m == 1:
        return parity([poly(Q), poly(one)])
    terms = []

    def pair(F, G):
        terms.extend([unit, F, G, parity(add(x, y) for x in F for y in G)])

    pair(poly(P), poly(Q))
    if m == 3:
        for i in range(m):
            pair(parity([mon(one, (i+1) % m), mon(one, (i+2) % m)]),
                 parity([origin, mon(one, i)]))
    return parity(terms)


def state_box(terms, m, ell):
    """Coefficient-wise carry bounds from ell steps of the recurrence."""
    for a in range(m):
        vectors = [g[a*ell:(a+1)*ell] for g in terms]
        lo = tuple(map(min, zip(*vectors)))
        hi = tuple(map(max, zip(*vectors)))
        for i in range(ell):
            lower = sum(lo)+sum(lo[i+1:])
            upper = sum(hi)+sum(hi[i+1:])+1
            yield range(lower, upper+1)


def component_masks(graph):
    """For each vertex give the mask of its strongly connected component."""
    seen, finish = set(), []
    rev = [[] for _ in graph]
    for v, edges in enumerate(graph):
        for u in edges:
            rev[u].append(v)
        stack = [v]
        while stack:
            z = stack.pop()
            if z < 0:
                finish.append(~z)
            elif z not in seen:
                seen.add(z)
                stack.append(~z)
                stack.extend(graph[z])
    result = [0]*len(graph)
    for v in reversed(finish):
        if result[v]:
            continue
        todo, part = [v], set()
        while todo:
            u = todo.pop()
            if not result[u] and u not in part:
                part.add(u)
                todo.extend(rev[u])
        mask = sum(1 << i for i in part)
        for u in part:
            result[u] = mask
    return result
