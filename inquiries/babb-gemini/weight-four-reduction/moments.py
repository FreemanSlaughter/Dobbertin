"""Machine-checkable periodicity certificates for the quadratic lift theorem.

Each comparison is of two entire states over F_2. Integer bit sets represent
matrix rows or independent polynomial coefficients. No floating point tests.
"""

from functools import cache

if not __debug__:
    raise SystemExit("Run Python without -O")


@cache
def G(r):
    """Coefficient bits of x^r+(1+x)^r as a polynomial in x(x+1)."""
    return r if r < 2 else G(r - 1) ^ (G(r - 2) << 1)


DIM = 31
IDENTITY = tuple(1 << a for a in range(DIM))
ZERO = (0,) * DIM


@cache
def carry(poly, bit, mark):
    """Transition matrix whose (a,b) entry is [z^(2b-a-mark)] poly^bit."""
    p = poly if bit else 1
    assert p.bit_length() <= 29
    rows = []
    for a in range(DIM):
        row = 0
        for j in range(p.bit_length()):
            if p >> j & 1 and (a + j + mark) % 2 == 0:
                b = (a + j + mark) // 2
                assert b < DIM
                row ^= 1 << b
        rows.append(row)
    return tuple(rows)


def product(left, right):
    out = []
    for mask in left:
        row = 0
        while mask:
            low = mask & -mask
            row ^= right[low.bit_length() - 1]
            mask ^= low
        out.append(row)
    return tuple(out)


def diagonal(matrix):
    return sum((matrix[a] >> a) & 1 for a in range(1, DIM)) % 2


@cache
def advance(poly, bit, pair):
    unmarked, marked = pair
    mat = carry(poly, bit, 0)
    a = product(marked, mat)
    b = product(unmarked, carry(poly, bit, 1))
    return product(unmarked, mat), tuple(x ^ y for x, y in zip(a, b))


# A, B, first state compared, length of period
FIXED = (
    (25, 32, 10, 18),
    (41, 16, 10, 180),
    (9, 48, 9, 36),
    (49, 8, 9, 180),
    (17, 40, 10, 198),
    (33, 24, 10, 18),
    (1, 56, 6, 180),
    (25, 1, 9, 12),
    (11, 2, 7, 12),
)


def fixed_states(a, b):
    p = G(a + b)
    l = G(abs(a - b)) << min(a, b)
    state = (((IDENTITY, ZERO), (IDENTITY, ZERO)),) * 17
    for i in range(6):
        state = tuple((advance(p, 1 ^ (j >> i & 1), ps),
                       advance(l, 1 ^ (j >> i & 1), ls))
                      for j, (ps, ls) in zip(range(1, 34, 2), state))
    while True:
        bits = tuple(diagonal(s) ^ diagonal(t) ^ diagonal(v)
                     for (s, t), (_, v) in state)
        yield state, bits
        state = tuple((advance(p, 1, ps), advance(l, 1, ls)) for ps, ls in state)


def poly(kind, coset):
    """Expand over F_4. Codes 0,1,2,3 mean 0,1,omega,omega^2 respectively."""
    def square(u):
        return (0, 1, 3, 2)[u]

    def times(u, v):
        if not (u and v):
            return 0
        return 1 + (u + v - 2) % 3

    def expand(u):
        # A factor (i,v) is y+v if i=0 and z+v if i=1.
        if kind == 0:
            factors = [(0, u)] * 6 + [(1, u), (1, square(u))]
        else:
            factors = [(0, u)] * 5 + [(0, square(u))] + [(1, u)] * 2
        p = {(0, 0): 1}
        for i, v in factors:
            q = {}
            for (a, b), c in p.items():
                q[a, b] = q.get((a, b), 0) ^ times(v, c)
                e = a + 1 - i, b + i
                q[e] = q.get(e, 0) ^ c
            p = q
        return p

    u = 2 * coset
    p, q = expand(u), expand(u ^ 1)
    out = set()
    for e in p.keys() | q.keys():
        c = p.get(e, 0) ^ q.get(e, 0)
        assert c in (0, 1) and e[0] <= 6 and e[1] <= 2
        if c:
            out.add(e)
    return out


def multiply(p, q):
    out = set()
    for a, b in p:
        for c, d in q:
            out ^= {(a + c, b + d)}
    return out


# For each coefficient of R^i S^j, bit 15*(w-1)+l is the coefficient
# for this particular (w,l). This packs 120 tests into each operation.
PAIRS = tuple((w, l) for w in range(1, 9) for l in range(15))
EXPONENTS = tuple((a, b) for a in range(17) for b in range(17))


def index(a, b):
    assert 0 <= a <= 16 and 0 <= b <= 16
    return 17 * a + b


def transition(factor):
    """Multiplication followed by the even-even Cartier operator."""
    assert all(a <= 14 and b <= 16 for a, b in factor)
    rows = tuple(tuple(index(2 * a - i, 2 * b - j) for i, j in factor
                       if 0 <= 2 * a - i <= 16 and 0 <= 2 * b - j <= 16)
                 for a, b in EXPONENTS)

    def step(state):
        out = []
        for row in rows:
            x = 0
            for k in row:
                x ^= state[k]
            out.append(x)
        return tuple(out)
    return step


def welch_states(kind, coset):
    p = poly(kind, coset)
    f = {(2 * a, 2 * b) for a, b in p}
    g = {(b, 2 * a) for a, b in p}
    steps = transition(multiply(f, g)), transition(g)
    initial = [0] * len(EXPONENTS)
    for k, (w, l) in enumerate(PAIRS):
        for i, j in p:
            initial[index(i + w + 2, j + l)] ^= 1 << k
    state = (tuple(initial),) * 8
    for i in range(4):
        state = tuple(steps[j >> i & 1](v)
                      for j, v in zip(range(1, 16, 2), state))
    while True:
        bits = tuple(sum((v[index(l, 2 * w)] >> k) & 1
                         for k, (w, l) in enumerate(PAIRS)) % 2 for v in state)
        yield state, bits
        state = tuple(steps[0](v) for v in state)


def check():
    assert {b for a, b, _, _ in FIXED if a + b == 57} == set(range(8, 57, 8))
    assert {(a, b) for a, b, _, _ in FIXED if a + b != 57} == {(25, 1), (11, 2)}
    for a, b, start, period in FIXED:
        distinct = a + b == 57
        assert period % (3 if distinct else 2) == 0
        states = fixed_states(a, b)
        for m in range(6, start + period + 1):
            state, bits = next(states)
            if m == start:
                first = state
            if m == start + period:
                assert state == first
            elif m >= start and (m % 3 if distinct else m % 2):
                assert any(bits), (a, b, m)
        assert start <= 14
    for kind, start, period in ((0, 7, 8), (1, 8, 24)):
        states = [welch_states(kind, c) for c in (0, 1)]
        for h in range(4, start + period + 1):
            (p, a), (q, b) = [next(g) for g in states]
            if h == start:
                first = (p, q)
            if h == start + period:
                assert (p, q) == first
            elif h >= 7:
                assert a != b, (kind, h)
    print("Full states and nonzero moments checked for 9 fixed and 2 Welch lifts.")


if __name__ == "__main__":
    check()
