"""Finite checks of the progression identities. Requires Python 3.10+."""
from math import gcd


def verify(n, p):
    q = 1 << n
    m = q - 1

    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x & q:
                x ^= q + p
        return z

    # A cyclic group containing every nonzero residue certifies the field.
    for a in range(2, q):
        table = [1]
        while len(table) <= m:
            x = mul(a, table[-1])
            if x == 1:
                break
            table.append(x)
        if len(table) == m and x == 1:
            break
    assert set(table) == set(range(1, q)) and x == 1
    log = {v: i for i, v in enumerate(table)}

    def power(x, k):
        return table[(log[x] * k) % m] if x else 0

    chi = []
    for x in range(q):
        z = x
        for _ in range(n-1):
            z = power(z, 2) ^ x
        assert z in {0, 1}
        chi.append(1-2*z)

    K = sum(chi[x ^ power(x, -1)] for x in range(1, q))
    G = sum(chi[power(x, 3) ^ power(x, -1)] for x in range(1, q))
    tests = 0
    for b in range(1, n):
        if gcd(n, b) != 1:
            continue
        r = 2**b
        h = pow(r+1, -1, m)
        roots = [0]*q
        J = 0
        for x in range(q):
            roots[power(x, r) ^ power(x, r+1)] += 1
            J += chi[power(x ^ power(x, 3), -h)]
        assert set(roots[1:]) <= {0, 1, 3}
        unique = sum(chi[y] for y in range(1, q) if roots[y] == 1)

        sigma = 0
        for u in range(2, q):
            a = u ^ power(u, r)
            v = u ^ power(u, 2)
            arg = table[(r*log[v]-(r+1)*log[a]) % m]
            sigma += chi[arg]
        assert sigma == 2 * unique == J - 2

        if b % 2:
            seen = set()
            for v in range(1, q):
                a = v
                for _ in range(b-1):
                    a = power(a, 2) ^ v
                Q = table[(r*log[v]-(r+1)*log[a]) % m]
                assert chi[v] == (1 if roots[Q] == 1 else -1)
                seen.add(Q)
            assert len(seen) == m
            e = pow((r+1)//3, -1, m)
            assert J == 1 + sum(chi[power(power(x, 2) ^ power(x, -1), e)]
                                for x in range(1, q))

        # Independent derivative comparison on the smaller fields.
        if n <= 9:
            d = 1 + r + r*r
            derivative = [power(x, d) ^ power(x ^ 1, d) for x in range(q)]
            count = 0
            for u in range(2, q):
                hits = sum(derivative[x] == derivative[x ^ u] for x in range(q))
                assert hits in (0, 4)
                count += bool(hits)
            assert 4*count == q+4-3*J

        # Compare both sums of Helleseth and Li's Open Problem 6.
        assert G == sum(chi[power(x, r+1) ^ power(x, -1)] for x in range(1, q))
        assert J == 1 + K
        tests += 1
    print(f"n={n:2d}  tested b={tests:2d}  K={K:5d}  Sigma={K-1:5d}  J={K+1:5d}  G={G:5d}")


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for n, p in ((3, 3), (5, 5), (7, 3), (9, 17), (11, 5), (13, 27), (15, 3), (17, 9)):
        verify(n, p)

