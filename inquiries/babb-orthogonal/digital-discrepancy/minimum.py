"""Minimum-mask graphs and the triple parity test. Standard library only."""
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations_with_replacement, product
from math import gcd

if not __debug__:
    raise SystemExit("Keep assertions enabled.")


def graph(delay):
    """Read pairs of input and positive output bits in the order of the paper."""
    if delay == 1:
        states = list(range(-3, 14))
        edges = [(c, (13*x - 3*y + c)//2, x, y)
                 for c in states for x, y in product(range(2), repeat=2)
                 if (13*x - 3*y + c) % 2 == 0]
        return states, edges
    assert delay in (2, 4)
    carry = range(-1, 3)
    states = list(product(product(range(2), repeat=3),
                          product(carry, repeat=delay)))
    index = {s: i for i, s in enumerate(states)}
    edges = []
    for i, (xs, cs) in enumerate(states):
        for x, c in product(range(2), carry):
            if delay == 2:
                y = xs[0] + xs[2] - x + c - 2*cs[0]
            else:
                y = x + xs[1] - xs[0] + cs[0] - 2*c
            if y in (0, 1):
                j = index[(xs[1:] + (x,), cs[1:] + (c,))]
                edges.append((i, j, x, y))
    return list(range(len(states))), edges


def odd_components(states, edges):
    """Two depth-first passes for components, with a parity test on each."""
    adj, rev = defaultdict(list), defaultdict(list)
    for i, j, x, y in edges:
        adj[i].append(j)
        rev[j].append(i)
    order, seen = [], set()
    for v in states:
        stack = [(v, False)]
        while stack:
            u, finished = stack.pop()
            if finished:
                order.append(u)
            elif u not in seen:
                seen.add(u)
                stack.append((u, True))
                stack.extend((j, False) for j in adj[u])
    assert len(order) == len(states) == len(seen)
    seen = set()
    for v in reversed(order):
        if v in seen:
            continue
        part, todo = {v: 0}, [v]
        seen.add(v)
        odd = False
        for u in todo:
            for j in rev[u]:
                if j not in seen:
                    part[j] = 1 - part[u]
                    todo.append(j)
                    seen.add(j)
                elif j in part and part[j] == part[u]:
                    odd = True
        if odd:
            yield set(part)


def reach(v, adj):
    todo = [v]
    found = {v}
    for u in todo:
        for j in adj[u]:
            if j not in found:
                found.add(j)
                todo.append(j)
    return found


def orient(delay, edge):
    """Label by input and negative output. Read with positive carry delay."""
    i, j, x, y = edge
    if delay == 2:
        i, j = j, i
    return i, j, x, 1-y


@lru_cache(maxsize=None)
def core(delay):
    states, edges = graph(delay)
    keep = []
    vertices = 0
    for part in odd_components(states, edges):
        inside = [e for e in edges if e[0] in part and e[1] in part]
        if any(len({e[t] for e in inside}) < 2 for t in (2, 3)):
            continue
        vertices += len(part)
        h = dict.fromkeys(part, 0)
        for _ in part:
            for i, j, x, y in inside:
                h[j] = min(h[j], h[i] + 1 + 2*(x-y))
        for i, j, x, y in inside:
            cost = 1 + 2*(x-y) + h[i] - h[j]
            assert cost >= 0
            keep.append((i, j, x, y, cost))

    # A closed walk of cost one uses one unit edge and a zero-cost return.
    adj, rev = defaultdict(set), defaultdict(set)
    for i, j, x, y, cost in keep:
        if not cost:
            adj[i].add(j)
            rev[j].add(i)
    zero, one = set(), set()
    for i, j, x, y, cost in keep:
        if cost != 1:
            continue
        fwd, back = reach(j, adj), reach(i, rev)
        if i in fwd:
            one.add((i, j, x, y))
            zero.update((a, b, r, s) for a, b, r, s, c in keep
                        if c == 0 and a in fwd and b in back)
    assert (len(states), len(edges), vertices, len(keep), len(zero), len(one)) == {
        1: (17, 34, 15, 30, 15, 3),
        2: (128, 256, 36, 72, 11, 3),
        4: (2048, 4096, 242, 484, 24, 5)
    }[delay]
    return tuple(orient(delay, e) for e in sorted(zero | one))


def transitions(edges):
    letters = [defaultdict(list) for _ in range(4)]
    for a, b, label, cost in edges:
        letters[label][a].append((b, cost))
    return letters


def target_graph(delay):
    return transitions((a, b, x+2*e, 0)
                       for a, b, x, e in map(lambda t: orient(delay, t), graph(delay)[1]))


def triple_graph(delay, cap):
    """Ordered triples, two queues of delayed carries, total cost at most cap."""
    starts = defaultdict(list)
    for total in range(cap+1):
        for places in combinations_with_replacement(range(2*delay), total):
            c = tuple(places.count(i) for i in range(2*delay))
            starts[c[0], c[delay]].append((total, c))

    def generate():
        for (a, b, x, y), (i, j, r, s), (l, m, u, v) in product(core(delay), repeat=3):
            for (p, q), histories in starts.items():
                # Only one choice of the two target bits makes both sums odd.
                g, h = x+r+u+p, y+s+v+q
                label = 1 - g%2 + 2*(1 - h%2)
                z, w = g//2, h//2
                for total, c in histories:
                    if total + z + w <= cap:
                        nxt = c[1:delay] + (z,) + c[delay+1:] + (w,)
                        yield (a, i, l, c), (b, j, m, nxt), label, z+w

    edges = list(generate())
    raw = len(edges)
    while True:
        sources = {e[0] for e in edges}
        sinks = {e[1] for e in edges}
        if sources == sinks:
            break
        vertices = sources & sinks
        edges = [e for e in edges if e[0] in vertices and e[1] in vertices]
    assert (raw, len(sources), len(edges)) == {
        (1, 2): (15984, 2634, 6926),
        (2, 2): (17897, 1798, 3481),
        (2, 3): (41747, 3619, 7450),
        (4, 2): (580492, 15085, 26253)
    }[delay, cap]
    return transitions(edges)


def advance(letters, word, cap, prior=None, mod=4):
    """Sparse path matrices over polynomials, truncated above degree cap."""
    if prior is None:
        prior = {(i, i, 0): 1 for i in letters[int(word[0])]}
    for t in word:
        nxt = Counter()
        for (i, u, c), value in prior.items():
            for j, a in letters[int(t)].get(u, ()):
                if a+c <= cap:
                    nxt[i, j, a+c] += value
        prior = nxt if not mod else {e: v % mod for e, v in nxt.items() if v % mod}
    return prior


def diagonal(table, degree):
    return sum(v for (a, b, c), v in table.items() if a == b and c == degree)


def first_family():
    graph3 = triple_graph(1, 2)
    covered = set()
    for mask in (385, 1027, 1537, 2401):
        e, rem = divmod(2**15-1 - 13*mask, 3)
        assert not rem and mask.bit_count() + e.bit_count() == 8
        prefix = ''.join(str(((mask >> i) & 1) + 2*((e >> i) & 1)) for i in range(15))
        table = advance(graph3, prefix, 2)
        for k in range(172):
            if k == 4:
                saved = table
            count = diagonal(table, 2) % 4
            assert count in (0, 2)
            if count:
                covered.add(k)
            table = advance(graph3, '20', 2, table)
        assert table == saved
    assert covered == set(range(172))


def other_families():
    for delay, cap, prefix, repeat, lead, period in (
            (2, 2, '00012210003', '0003', 1, 4),
            (2, 3, '0001003310003', '0003', 2, 4),
            (4, 2, '1210201002100', '2100', 0, 1),
            (4, 2, '121020202020100', '2100', 0, 1)):
        targets = target_graph(delay)
        table = advance(targets, prefix, 0, mod=None)
        assert diagonal(table, 0) == 1
        assert advance(targets, repeat, 0, table, mod=None) == table
        assert sum(int(t).bit_count() for t in prefix) == len(prefix)//2 + cap-1
        assert sum(int(t).bit_count() for t in repeat) == 2
        assert all({(int(t) >> bit) & 1 for t in prefix} == {0, 1} for bit in (0, 1))
        graph3 = triple_graph(delay, cap)
        mod = 4 if delay == 2 else None
        table = advance(graph3, prefix, cap, mod=mod)
        for k in range(lead+period):
            if k == lead:
                saved = table
            count = diagonal(table, cap)
            assert (count % 4 == 2 if mod else count == 6)
            table = advance(graph3, repeat, cap, table, mod=mod)
        assert table == saved


def exponents(n):
    k, u = n//2, n//4
    M = (1 << n)-1
    return 13*pow(3, -1, M) % M, (3 << (k-1)) - 1, (2 << (2*u)) - (2 << u) + 1


def checks():
    for n in range(5, 260, 2):
        k, u = n//2, n//4
        M = (1 << n)-1
        D = exponents(n)
        a = pow(4, -1, n)
        assert ((D[2] << (0 if n % 4 == 1 else (2*a) % n))
                - 1 - (1 << (2*a % n)) + (1 << (3*a % n))) % M == 0
        assert (8*D[1]*(D[1]+2)) % M == 1
        for d, j in zip(D, (1, (1 << (k-1))+1,
                           (1 << u)+1 + (0 if n%4 == 1 else (4 << (2*u))))):
            assert 0 < j < M and gcd(d, M) == 1
            assert j.bit_count() + ((-j*d) % M).bit_count() == k+1
            if n <= 15:
                assert min(i.bit_count()+((-d*i) % M).bit_count() for i in range(1, M)) == k+1

    # Primitive moduli. A full cycle supplies an independent derivative test.
    for n, f in ((3, 11), (5, 37), (7, 131)):
        M = (1 << n)-1
        a, group = 1, []
        for _ in range(M):
            group.append(a)
            a <<= 1
            if a > M:
                a ^= f
        assert a == 1 and set(group) == set(range(1, M+1))
        for d in exponents(n):
            values = [0]*(M+1)
            for i, a in enumerate(group):
                values[a] = group[d*i % M]
            image = {values[i] ^ values[i+1] for i in range(0, M, 2)}
            assert (len(image) == 1 << (n-1)) == (n in (5, 7))

    # Ordinary orientations, including the unrotated quartic exponent.
    for n, i, target, count in (
            (9, 0, 37, 3), (11, 0, 37, 13), (13, 0, 37, 13),
            (9, 1, 1, 1), (9, 2, 7, 3), (11, 2, 39, 1)):
        M = (1 << n)-1
        d = exponents(n)[i]

        def weight(j):
            return j.bit_count()+((-d*j) % M).bit_count()

        masks = {j for j in range(1, M) if weight(j) == n//2+1}
        assert weight(M-target) > n+2
        assert sum((z := (-target-x-y) % M) in masks and x < y < z
                   for x in masks for y in masks) == count


def verify():
    checks()
    first_family()
    other_families()
    print('Three minimum-mask graphs and all triple parity recurrences verified')


if __name__ == "__main__":
    verify()
