"""Check the initial form at the exact half by truncated series over GF(256)."""
from random import Random

from gf2poly import Field


def check(m, field, z, t, u):
    """Evaluate along u*epsilon, t*epsilon through degree E+2."""
    E = (m-1) & -(m-1)
    K = m-1-E
    length = E+3
    M, D, P = field.mul, field.div, field.pw

    def h(i):
        return P(z, i) ^ P(z ^ 1, i)

    if not h(m):
        return False

    def add(f, g):
        return field.padd(f, g)[:length]

    def mul(f, g):
        return field.pmul(f, g)[:length]

    def power(f, d):
        out = [1]
        while d:
            if d & 1:
                out = mul(out, f)
            d //= 2
            if d:
                f = mul(f, f)
        return out

    def div(f, g):
        out = []
        for i in range(length):
            c = f[i] if i < len(f) else 0
            for j in range(1, min(len(g), i+1)):
                c ^= M(out[i-j], g[j])
            out.append(D(c, g[0]))
        return field.trim(out)

    def row(x, y):
        return add(mul(power(x, m), y),
                   mul(power(add(x, [1]), m), add(y, [1])))

    x0, x1, y0 = [z], [z, u], [z, t]
    # Solve the original first equation directly for y1.
    b = row(x0, x1)
    g = power(add(y0, [1]), m)
    y1 = div(add(b, g), add(power(y0, m), g))
    assert not any(add(b, row(y0, y1)))
    residual = add(row(x1, x0), row(y1, y0))

    a = D(h(m-1), h(m))
    A = h(K) ^ M(a, h(K+1))
    B = A if E > 2 else h(K) ^ M(M(a, a), h(K+2))
    assert A == D(P(M(z, z ^ 1), K), h(m))
    predicted = M(M(t, P(u, E)), M(A, u) ^ M(B, t))
    assert field.trim(residual) == field.trim([0]*(E+2)+[predicted]), (m, z, t, u)
    return True


def main():
    field = Field(8)
    rand = Random(99)
    passed = 0
    exponents = list(range(3, 148, 2)) + [193, 225, 255, 257]
    for m in exponents:
        for _ in range(9):
            passed += check(m, field, rand.randrange(2, 256),
                            rand.randrange(256), rand.randrange(256))
    assert passed == 680
    print("Exact-half expansions checked", passed,
          "with zero denominators skipped", 9*len(exponents)-passed)
    m = 11
    bound = 3 + m*m*(3*m*m-4*m+2)
    assert bound == 38844 and 2**30 < bound**2 < 2**31
    print("For m=11, B =", bound, "and h >= 31 suffices")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Keep assertions enabled.")
    main()
