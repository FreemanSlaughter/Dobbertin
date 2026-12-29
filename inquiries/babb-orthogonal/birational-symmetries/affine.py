"""Exact graph stabilizers for binary monomials, 2 <= n <= 10.

Run "python3 affine.py" to recompute and check every row in affine.csv.
Run "python3 affine.py --write" to regenerate it. Uses only Python >= 3.10
standard-library modules. The group formulas and proofs are in affine.tex.
"""

from collections import Counter, defaultdict
import csv
from functools import lru_cache
from math import factorial, gcd, prod
from pathlib import Path


CSV = Path(__file__).with_suffix(".csv")
MODULUS = {2: 0x7, 3: 0xB, 4: 0x13, 5: 0x25, 6: 0x43,
           7: 0x83, 8: 0x11D, 9: 0x211, 10: 0x409}
HEADER = ("n", "d", "modulus_hex", "representative", "swap_to_rep",
          "output_squarings_to_rep", "standard_families_in_class", "delta",
          "APN", "rank", "d_squared_frobenius", "induced_group_at_rep",
          "induced_order", "pointwise_kernel", "ambient_order",
          "index_over_singer_semilinear", "proof", "pair_anchor_at_rep")


def check(statement, evidence):
    if not statement:
        raise ValueError(evidence)


def gl(k, q):
    return prod(q**k - q**j for j in range(k))


def rank(xs):
    basis = {}
    for x in xs:
        while x:
            bit = x.bit_length()
            if bit not in basis:
                basis[bit] = x
                break
            x ^= basis[bit]
    return len(basis)


@lru_cache(None)
def powers(n):
    """The polynomial residue X must generate every nonzero residue."""
    q = 1 << n
    x = 1
    table = []
    for _ in range(q - 1):
        table.append(x)
        x <<= 1
        if x >= q:
            x ^= MODULUS[n]
    check(x == 1 and set(table) == set(range(1, q)), ("field", n))
    return table


def graph(n, d):
    table = powers(n)
    points = [0] * (1 << n)
    for j, x in enumerate(table):
        points[x] = x | (table[j*d % len(table)] << n)
    return points


def orbit(n, d):
    modulus = (1 << n) - 1
    return [1 + ((d << j) - 1) % modulus for j in range(n)]


def reduction(n, d):
    """Swap coordinates if needed, then square the output j times."""
    modulus = (1 << n) - 1
    choices = [(v, 0, j) for j, v in enumerate(orbit(n, d))]
    if gcd(d, modulus) == 1:
        choices += [(v, 1, j) for j, v in enumerate(orbit(n, pow(d, -1, modulus)))]
    return min(choices, key=lambda t: (t[0].bit_count() > 2, t))


def families(n):
    result = defaultdict(list)

    def add(name, d):
        result[reduction(n, d)[0]].append(name)

    m = n // 2
    for i in range(1, m + 1):
        if gcd(n, i) == 1:
            add(f"Gold({i})", 2**i + 1)
            add(f"Kasami({i})", 4**i - 2**i + 1)
    if n % 2:
        add("Welch", 2**m + 3)
        add("Niho", 2**m + 2**(m//2 if m % 2 == 0 else (3*m+1)//2) - 1)
        add("Inverse", (1 << n) - 2)
    if n % 5 == 0:
        add("Dobbertin", sum(2**(j*(n//5)) for j in range(1, 5)) - 1)
    return result


def cones(n):
    """Find exactly the projective cone exponents used by the theorem."""
    result = {}
    if n % 2 == 0:
        m = n // 2
        Q = 1 << m
        for i in range(1, m//2 + 1):
            s = 1 << i
            for sign in (-1, 1):
                if gcd(s + sign, Q + 1) != 1:
                    continue
                e, = [z for z in range(1, Q*Q, Q-1)
                      if (z*(s + sign) - (s - sign)) % (Q + 1) == 0]
                r = reduction(n, e)[0]
                check(result.setdefault(r, i) == i, ("cone collision", n, r))
    return result


@lru_cache(None)
def cycles_and_masks(n):
    """Put the non-root vertices in consecutive Frobenius cycles."""
    q = 1 << n
    square = [z >> n for z in graph(n, 2)]
    seen = {0, 1}
    cycles = []
    ends = defaultdict(int)
    for x in range(2, q):
        if x in seen:
            continue
        cycle = []
        while x not in seen:
            cycle.append(x)
            seen.add(x)
            x = square[x]
        check(x == cycle[0], ("bad cycle", n, x))
        cycles.append(cycle)
        ends[len(cycle)-1] |= 1 << (len(seen)-3)
    keep = ((1 << (q-2)) - 1) ^ sum(ends.values())
    return cycles, keep, tuple(ends.items())


def pair_certificate(n, points, dimension, target):
    """Prove the unordered {0,1} stabilizer has at most target elements.

    A label is computed for every vertex pair. Frobenius preserves both
    roots. It suffices to compute one row per orbit and rotate its mask.
    Packed labels use n bits each for two multiplicities and a cardinality.
    """
    q = 1 << n
    mult = [0] * (q*q)
    for i, x in enumerate(points):
        for y in points[:i]:
            mult[x ^ y] += 1
    cycles, keep, ends = cycles_and_masks(n)
    vertices = [points[i] for cycle in cycles for i in cycle]
    rows, masks = [], []
    u = points[1]
    for cycle in cycles:
        x = points[cycle[0]]
        row = [(mult[x ^ y] << n) | mult[x ^ y ^ u] for y in vertices]
        rows.append(row)
        mask = sum(1 << j for j, z in enumerate(row) if z & (q-1))
        masks.append(mask)
        for _ in cycle[1:]:
            mask = ((mask & keep) << 1) + sum((mask & e) >> k for k, e in ends)
            masks.append(mask)

    keys, colors = {}, []
    for cycle, row in zip(cycles, rows):
        x = points[cycle[0]]
        mask = masks[len(colors)]
        row[:] = [(z << n) | (mask & b).bit_count() for z, b in zip(row, masks)]
        key = (tuple(sorted((mult[x], mult[x ^ u]))), tuple(sorted(row)))
        colors.extend([keys.setdefault(key, len(keys))] * len(cycle))

    sizes = Counter(colors)
    start = 0
    for cycle, row in zip(cycles, rows):
        if sizes[colors[start]] == target:
            sums = defaultdict(int)
            for y, label, color in zip(vertices, row, colors):
                sums[label, color] ^= y | (q*q)
            # The root sum and every homogeneous cell sum are fixed.
            if rank([u, *sums.values()]) == dimension + 1:
                return cycle[0]
        start += len(cycle)
    raise ValueError(("no pair certificate", n, target))


def gold_four(points):
    """Count linear maps stabilizing the graph and fixing P_1 at n=4."""
    mult = Counter(x ^ y for i, x in enumerate(points) for y in points[:i])
    labels = [[(mult[x ^ y], mult[x ^ y ^ points[1]]) for y in points]
              for x in points]
    colors = [sorted(row) for row in labels]

    def extend(partial):
        if len(partial) == 16:
            return 1
        x = next(i for i in range(16) if i not in partial)
        total = 0
        for y in range(16):
            if y in partial.values() or colors[x] != colors[y]:
                continue
            if any(labels[x][i] != labels[y][j] for i, j in partial.items()):
                continue
            more = partial | {x: y}
            if rank(points[i] for i in more) == rank(
                    points[i] | (points[j] << 8) for i, j in more.items()):
                total += extend(more)
        return total

    count = extend({0: 0, 1: 1})
    check(count == 24, ("Gold n=4", count))
    return 16 * 15 * count


def group(n, d, points, dimension, cone_index):
    """Return induced group description, order, proof tag and anchor."""
    q, M = 1 << n, (1 << n) - 1
    if d == 1:
        return f"AGL({n},2)", q * gl(n, 2), "linear", ""
    if d == M and n >= 3:
        return f"GL({n},2)", gl(n, 2), "punctured", ""
    if d.bit_count() == 2:
        check(d - 1 == 1 << (d.bit_length()-1), ("quadratic", n, d))
        k = gcd(n, d.bit_length()-1)
        m, Q = n // k, 1 << k
        if n == 3:
            return "S8", factorial(8), "affine circuit", ""
        if m <= 3:
            return f"AGammaL({m},{Q})", q*k*gl(m, Q), "polar", ""
        if m == 4:
            order = q*(2*k)*gl(2, Q*Q)
            if n == 4:
                check(order == gold_four(points), ("Gold order", n))
            proof = "polar+enumeration" if n == 4 else "polar"
            return f"AGammaL(2,{Q*Q})", order, proof, ""
        return f"AGammaL(1,{q})", q*M*n, "polar", ""
    if cone_index is not None:
        m, Q = n//2, 1 << (n//2)
        kernel = gl(2, 1 << (m//2)) if 2*cone_index == m else Q-1
        return f"Cone({Q},{cone_index})", kernel*m*Q*(Q*Q-1), "cone", ""
    swap = d*d % M in orbit(n, 1)
    target = 2*n if swap else n
    anchor = pair_certificate(n, points, dimension, target)
    proof = "pair+Laurent" if d == q//2-1 and n >= 6 else "pair"
    return "Singer+swap" if swap else "Singer", target*M, proof, anchor


def compute():
    for n in range(2, 11):
        q, M = 1 << n, (1 << n) - 1
        names, cone = families(n), cones(n)
        for_rep = {}
        for d in range(1, q):
            r, flip, j = reduction(n, d)
            if r not in for_rep:
                points = graph(n, r)
                dim = rank(points)
                check(dim == len(set(orbit(n, r) + orbit(n, 1))), ("rank", n, r))
                delta = max(Counter((points[x] ^ points[x ^ 1]) >> n
                                    for x in range(q)).values())
                check((delta == 2) == (r in names), ("family coverage", n, r))
                label, order, proof, anchor = group(n, r, points, dim, cone.get(r))
                kernel = (1 << (dim*(2*n-dim))) * gl(2*n-dim, 2)
                check(order % (M*n) == 0, ("Singer index", n, r))
                for_rep[r] = (delta, dim, label, order, kernel, proof, anchor)
            delta, dim, label, order, kernel, proof, anchor = for_rep[r]
            twist = next((i for i in range(n) if d*d % M == 1 << i), "")
            yield (n, d, hex(MODULUS[n]), r, flip, j, "|".join(names.get(r, [])),
                   delta, int(delta == 2), dim, twist, label, order, kernel,
                   order*kernel, order*kernel//(M*n), proof, anchor)


def verify_affine(path=CSV):
    """Recompute the complete table, rejecting omissions or extra rows."""
    count = 0
    with Path(path).open(newline="", encoding="ascii") as stream:
        reader = csv.reader(stream)
        check(next(reader, None) == list(HEADER), "wrong affine table header")
        for row in compute():
            count += 1
            actual = next(reader, None)
            check(actual == list(map(str, row)), ("affine row", count, actual, row))
        check(next(reader, None) is None, "extra affine rows")
    return count


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate affine.csv")
    if parser.parse_args().write:
        records = list(compute())
        with CSV.open("w", newline="", encoding="ascii") as output:
            writer = csv.writer(output, lineterminator="\n")
            writer.writerow(HEADER)
            writer.writerows(records)
        print(f"Wrote {len(records)} affine rows.")
    else:
        print(f"Verified {verify_affine()} affine rows.")
