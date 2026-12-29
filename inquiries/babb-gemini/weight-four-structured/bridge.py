"""Macaulay certificates for the triple-incidence curves in product.tex.

All coefficients lie in GF(16) or GF(32). Multiplying the indicated equations
by monomials yields rows in bidegree (10,10). The two pure cubics are removed
by monic division. Each of the seven remaining equations is used.
"""

from functools import cache


def arithmetic(bits):
    modulus = {4: 0b10011, 5: 0b100101}[bits]
    size = 1 << bits

    def multiply(a, b):
        value = 0
        while b:
            if b & 1:
                value ^= a
            a <<= 1
            if a >= size:
                a ^= modulus
            b >>= 1
        return value

    table = [[multiply(a, b) for b in range(size)] for a in range(size)]
    # Existence of all these inverses checks irreducibility as well.
    inverse = [0] + [row.index(1) for row in table[1:]]
    cube = [multiply(a, multiply(a, a)) for a in range(size)]
    return table, inverse, cube


def add(*polys):
    result = {}
    for poly in polys:
        for term, value in poly.items():
            result[term] = result.get(term, 0) ^ value
    return {term: value for term, value in result.items() if value}


def derivative(poly, variable):
    return {term - variable: c for term, c in poly.items() if term & variable}


def cubes(variables):
    # In characteristic two the fourth cubic is (a^2+b^2+c^2)(a+b+c).
    return [{3 * x: 1} for x in variables] + [{2 * x + y: 1 for x in variables for y in variables}]


def has_full_rank(bits, p, r):
    mul, inv, cube = arithmetic(bits)

    def scale(poly, scalar):
        if not scalar:
            return {}
        row = mul[scalar]
        return {t: row[c] for t, c in poly.items()}

    def product(u, v):
        return add(*({i + j: mul[a][b] for j, b in v.items()} for i, a in u.items()))

    # Pack the six exponents in disjoint five-bit fields. All are <= 10.
    a, b, c, d, e, f = [1 << (5 * i) for i in range(6)]
    u, v = (a, b, c), (d, e, f)
    left = add(*(scale(x, cube[t]) for x, t in zip(cubes(u), p)))
    right = add(*(scale(x, cube[t]) for x, t in zip(cubes(v), r)))
    edge = add(*(product(x, y) for x, y in zip(cubes(u), cubes(v))))

    def minors(poly, variables):
        for i, j in ((0, 1), (0, 2), (1, 2)):
            x, y = variables[i], variables[j]
            yield add(
                product(derivative(poly, x), derivative(edge, y)),
                product(derivative(poly, y), derivative(edge, x)),
            )

    def rules(poly, lead):
        assert poly[lead]
        return {t - lead: mul[inv[poly[lead]]][w] for t, w in poly.items() if t != lead}

    first, second = rules(left, 3 * a), rules(right, 3 * d)

    def basis(x, y, z, n):
        return [
            i * x + j * y + (n - i - j) * z for i in range(min(n, 2) + 1) for j in range(n - i + 1)
        ]

    def pairs(i, j):
        return [x + y for x in basis(*u, i) for y in basis(*v, j)]

    columns = {x: i for i, x in enumerate(pairs(10, 10))}
    assert len(columns) == 900

    @cache
    def normal_form(t):
        if (t & 31) >= 3:
            reductions = first
        elif ((t >> 15) & 31) >= 3:
            reductions = second
        else:
            return {columns[t]: 1}
        return add(*(scale(normal_form(t + delta), coeff) for delta, coeff in reductions.items()))

    # A row has one packed binary vector per coefficient bit.
    @cache
    def linear_map(x):
        return [[k for k in range(bits) if mul[x][1 << k] >> j & 1] for j in range(bits)]

    def times(row, x):
        out = []
        for indices in linear_map(x):
            value = 0
            for j in indices:
                value ^= row[j]
            out.append(value)
        return out

    pivots = {}

    def insert(row):
        while any(row):
            high = max(row).bit_length() - 1
            coefficient = sum(((v >> high) & 1) << j for j, v in enumerate(row))
            if high not in pivots:
                pivots[high] = {1: times(row, inv[coefficient])}
                return
            multiples = pivots[high]
            if coefficient not in multiples:
                multiples[coefficient] = times(multiples[1], coefficient)
            for j, w in enumerate(multiples[coefficient]):
                row[j] ^= w

    for polys, i, j in (([edge], 3, 3), (minors(left, u), 4, 3), (minors(right, v), 3, 4)):
        for poly in polys:
            for shift in pairs(10 - i, 10 - j):
                row = [0] * bits
                for term, z in poly.items():
                    for index, w in normal_form(term + shift).items():
                        value = mul[z][w]
                        while value:
                            bit = value & -value
                            row[bit.bit_length() - 1] ^= 1 << index
                            value ^= bit
                insert(row)
                if len(pivots) == len(columns):
                    return True
    return False


def check():
    if not __debug__:
        raise RuntimeError("Run without -O")
    base = (1, 2, 0, 3)
    for bits, left, twists in ((5, base, range(5)), (4, (1, 3, 2, 0), (1, 3))):
        mul, inv, cube = arithmetic(bits)
        for point in (base, left):
            a, b, c, d = point
            assert not (a ^ b ^ c ^ d)
            assert point.count(0) == 1  # the pure cubic is smooth
            assert cube[a] != cube[d]
        if bits == 4:
            z = 0
            for x, y in zip(base, left):
                z ^= mul[cube[x]][cube[y]]
            assert z == 0
        for s in twists:
            right = base
            for _ in range(s):
                right = tuple(mul[x][x] for x in right)
            assert has_full_rank(bits, left, right), (bits, s)
    print("Bridge checks passed. All seven bidegree (10,10) matrices have rank 900.")


if __name__ == "__main__":
    check()
