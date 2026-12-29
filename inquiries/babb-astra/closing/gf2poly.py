"""Polynomials over GF(2^r) for small experiments (pure Python).

Field elements are integers below 2^r, multiplied through log tables.
Polynomials are lists of field elements in increasing degree with no
trailing zeros.  Only what the experiments need is implemented: arithmetic,
gcd, and distinct-degree factorization, which yields the degrees of the
irreducible factors (the cycle type of Frobenius on the roots).
"""

_IRRED = {5: 0x25, 6: 0x43, 7: 0x83, 8: 0x11d, 10: 0x409, 11: 0x805, 12: 0x1053, 13: 0x201b, 14: 0x4443,
          15: 0x8003, 16: 0x1100b}


class Field:
    def __init__(self, r):
        self.r = r
        self.q = 1 << r
        mod = _IRRED[r]
        self.exp = [0] * (2 * self.q)
        self.log = [0] * self.q
        x = 1
        for i in range(self.q - 1):
            if self.log[x]:
                raise ValueError("nonprimitive modulus")
            self.exp[i] = x
            self.log[x] = i
            x <<= 1
            if x & self.q:
                x ^= mod
        if x != 1 or len(set(self.exp[:self.q-1])) != self.q-1:
            raise ValueError("nonprimitive modulus")
        for i in range(self.q - 1, 2 * self.q):
            self.exp[i] = self.exp[i - (self.q - 1)]

    def mul(self, a, b):
        if a == 0 or b == 0:
            return 0
        return self.exp[self.log[a] + self.log[b]]

    def inv(self, a):
        if not a:
            raise ZeroDivisionError
        return self.exp[(self.q - 1 - self.log[a]) % (self.q - 1)]

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def pw(self, a, k):
        """a^k for any integer k (a nonzero if k < 0)."""
        if a == 0:
            if k < 0:
                raise ZeroDivisionError
            return 1 if k == 0 else 0
        return self.exp[(self.log[a] * k) % (self.q - 1)]

    # ---- polynomials ----
    @staticmethod
    def trim(f):
        while f and f[-1] == 0:
            f.pop()
        return f

    def padd(self, f, g):
        if len(f) < len(g):
            f, g = g, f
        h = list(f)
        for i, c in enumerate(g):
            h[i] ^= c
        return self.trim(h)

    def pscale(self, f, c):
        return self.trim([self.mul(a, c) for a in f])

    def pmul(self, f, g):
        if not f or not g:
            return []
        h = [0] * (len(f) + len(g) - 1)
        exp, log = self.exp, self.log
        for i, a in enumerate(f):
            if a:
                la = log[a]
                for j, b in enumerate(g):
                    if b:
                        h[i + j] ^= exp[la + log[b]]
        return self.trim(h)

    def pdivmod(self, f, g):
        f = list(f)
        dg = len(g) - 1
        assert dg >= 0
        ilc = self.inv(g[-1])
        qt = [0] * max(len(f) - dg, 0)
        exp, log = self.exp, self.log
        for i in range(len(f) - 1, dg - 1, -1):
            c = f[i]
            if c:
                c = self.mul(c, ilc)
                qt[i - dg] = c
                lc = log[c]
                for j, b in enumerate(g):
                    if b:
                        f[i - dg + j] ^= exp[lc + log[b]]
        return self.trim(qt), self.trim(f[:dg])

    def pmod(self, f, g):
        return self.pdivmod(f, g)[1]

    def pgcd(self, f, g):
        f, g = list(f), list(g)
        while g:
            f, g = g, self.pmod(f, g)
        if f:
            f = self.pscale(f, self.inv(f[-1]))
        return f

    def ppow(self, f, k):
        res = [1]
        if k < 0:
            raise ValueError("negative polynomial exponent")
        while k:
            if k & 1:
                res = self.pmul(res, f)
            k >>= 1
            if k:
                f = self.pmul(f, f)
        return res

    def pderiv(self, f):
        return self.trim([f[i] if i & 1 else 0 for i in range(1, len(f))])

    def peval(self, f, x):
        v = 0
        for c in reversed(f):
            v = self.mul(v, x) ^ c
        return v

    def pcompose_affine(self, f, a, b):
        """f(aX + b)."""
        res = []
        lin = self.trim([b, a])
        for c in reversed(f):
            res = self.pmul(res, lin)
            res = self.padd(res, [c] if c else [])
        return res

    def psqmod(self, f, m):
        """f^2 mod m (squaring is additive in characteristic two)."""
        h = [0] * (2 * len(f) - 1) if f else []
        for i, a in enumerate(f):
            h[2 * i] = self.mul(a, a)
        return self.pmod(self.trim(h), m)

    def frob(self, f, m):
        """f^(2^r) mod m."""
        for _ in range(self.r):
            f = self.psqmod(f, m)
        return f

    def squarefree_part(self, f):
        """Radical of f together with a flag telling whether f was squarefree."""
        if not f:
            raise ValueError("zero polynomial has no finite factor pattern")
        if len(f) == 1:
            return [1], True
        d = self.pderiv(f)
        if not d:
            # f is a square: take the square root
            rt = [self.pw(f[i], self.q // 2) for i in range(0, len(f), 2)]
            return self.squarefree_part(rt)[0], False
        g = self.pgcd(f, d)
        if len(g) == 1:
            return self.pscale(f, self.inv(f[-1])), True
        h = self.pdivmod(f, g)[0]
        # g may still contain new primes when multiplicities are even
        gr = self.squarefree_part(g)[0]
        k = self.pgcd(h, gr)
        rest = gr
        while len(k) > 1:
            rest = self.pdivmod(rest, k)[0]
            k = self.pgcd(rest, k)
        rad = self.pmul(h, rest) if len(rest) > 1 else h
        return self.pscale(rad, self.inv(rad[-1])), False

    def ddf_degrees(self, f):
        """Sorted degrees of the irreducible factors of a squarefree f."""
        out = []
        f = self.pscale(f, self.inv(f[-1]))
        x = [0, 1]
        h = self.pmod(x, f) if len(f) > 2 else x
        d = 0
        while len(f) - 1 >= 2 * (d + 1):
            d += 1
            h = self.frob(h, f)
            g = self.pgcd(self.padd(h, x), f)
            if len(g) > 1:
                out += [d] * ((len(g) - 1) // d)
                f = self.pdivmod(f, g)[0]
                h = self.pmod(h, f) if len(f) > 1 else []
        if len(f) > 1:
            out.append(len(f) - 1)
        return sorted(out)
