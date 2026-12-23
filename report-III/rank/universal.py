"""Compare integer moment formulas with derivative multiplicities. Python 3.10+."""
from collections import Counter


def moments(n, d):
    M = (1 << n) - 1
    r = [0] + [1 + (d * i - 1) % M for i in range(1, M)]
    p = [0] * M
    for k in range(1, M):
        if not k & 1:
            p[k] = p[k // 2]
            continue
        h = k ^ (1 << (k.bit_length() - 1))
        u = h
        while True:
            x, y = r[u], r[k ^ u]
            p[k] ^= int((x | y) == M and not (x == y == M))
            if not u:
                break
            u = (u - 1) & h
    return p


def rank(p):
    L = (len(p) + 1) // 2
    bits = sum(v << i for i, v in enumerate(p))
    pivots = {}
    for i in range(L):
        row = (bits >> i) & ((1 << L) - 1)
        while row:
            j = row.bit_length()
            if j not in pivots:
                pivots[j] = row
                break
            row ^= pivots[j]
    return len(pivots)


def second(p):
    return sum(p[k] * p[-k] for k in range(1, (len(p) + 1) // 2)) % 2


def field(n):
    q = 1 << n
    # Irreducible binary polynomial, including the leading coefficient.
    modulus = {2:7, 3:11, 4:19, 5:37, 6:67, 7:131, 8:285,
               9:529, 10:1033, 11:2053}[n]

    def mul(x, y):
        r = 0
        while x:
            if x & 1:
                r ^= y
            y <<= 1
            if y >= q:
                y ^= modulus
            x >>= 1
        return r

    def power(x, k):
        v = 1
        while k:
            if k & 1:
                v = mul(v, x)
            k >>= 1
            x = mul(x, x)
        return v

    assert all(power(i, q - 1) == 1 for i in range(1, q))
    return mul, power


def compare(n, d, mul, power):
    q = 1 << n
    p = moments(n, d)
    vals = [power(i, d) ^ power(i + 1, d) for i in range(0, q, 2)]
    counts = Counter(vals)
    odd = [x for x, v in counts.items() if v % 2]
    assert rank(p) == len(odd)
    assert (len(odd) == q // 2) == (max(counts.values()) == 1)
    weights = [1] * len(odd)
    for s in p:
        v = 0
        for i, x in enumerate(odd):
            v ^= weights[i]
            weights[i] = mul(x, weights[i])
        assert v == s
    delta = counts[0] % 2
    W = len(odd) - delta
    assert ((W >> 1) & 1) == (delta ^ second(p))
    return len(odd), second(p), Counter(counts.values())


if __name__ == '__main__':
    for n in range(2, 9):
        f = field(n)
        hits = 0
        for d in range(1, 1 << n):
            r, b, _ = compare(n, d, *f)
            hits += int(r == 1 << (n - 1))
        print('n', n, 'all powers verified, APN exponents', hits)
    f = field(11)
    assert compare(11, 11, *f)[:2] == (672, 0)
    for d in (7, 11, 13, 19, 23, 27, 29, 31, 35, 37, 39, 41, 43, 45, 47, 49):
        p = moments(11, d)
        print('n 11 d', d, 'rank', rank(p), 'parity', second(p))
