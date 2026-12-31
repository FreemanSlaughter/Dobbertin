"""Norm certificates in an extension presented over a binary subfield."""
import csv
import functools
import math
from random import Random


def prime(n):
    return n > 1 and all(n % i for i in range(2, math.isqrt(n)+1))


def prime_divisors(n):
    return [i for i in range(2, n+1) if n % i == 0 and prime(i)]


def mod(x, p):
    while (k := x.bit_length() - p.bit_length()) >= 0:
        x ^= p << k
    return x


def gcd(x, y):
    while y:
        x, y = y, mod(x, y)
    return x


def irreducible(p):
    n = p.bit_length()-1
    if n < 2 or p & 1 == 0:
        return False
    z = 2
    check = {n//i for i in prime_divisors(n)}
    for j in range(1, n+1):
        z = mod(int(bin(z)[2:], 4), p)
        if j in check and gcd(z ^ 2, p) != 1:
            return False
    return z == 2


@functools.lru_cache(None)
def field_poly(m):
    p = (1 << m)+1
    while not irreducible(p):
        p += 2
    return p


class K:
    def __init__(self, m, f):
        assert f.bit_length() == 1+m and irreducible(f)
        self.m, self.q, self.f = m, 1 << m, f
        # For modest subfields use a table, after checking the entire cycle.
        self.fast = m <= 16
        if self.fast:
            for s in range(2, self.q):
                e = [1]
                while len(e) < self.q:
                    x = self.poly_mul(e[-1], s)
                    if x == 1:
                        break
                    e.append(x)
                if len(e) == self.q-1:
                    assert len(set(e)) == self.q-1
                    self.exp = e*2
                    self.log = {u: i for i, u in enumerate(e)}
                    break
            assert self.exp

    def poly_mul(self, x, y):
        a = 0
        while y:
            a ^= x << ((y & -y).bit_length()-1)
            y &= y-1
        return mod(a, self.f)

    def mul(self, x, y):
        if self.fast:
            return self.exp[self.log[x]+self.log[y]] if x and y else 0
        return self.poly_mul(x, y)

    def inv(self, x):
        assert x
        f, u, v = self.f, 1, 0
        while x != 1:
            k = x.bit_length()-f.bit_length()
            if k < 0:
                x, f, u, v = f, x, v, u
                k = -k
            x ^= f << k
            u ^= v << k
        return mod(u, self.f)

    def power(self, x, i):
        if not x:
            assert i >= 0
            return int(i == 0)
        if self.fast:
            return self.exp[(i*self.log[x]) % (self.q-1)]
        if i < 0:
            x, i = self.inv(x), -i
        a = 1
        while i:
            if i & 1:
                a = self.mul(a, x)
            x = mod(int(bin(x)[2:], 4), self.f)
            i >>= 1
        return a

    def eval(self, p, y):
        a = 0
        for x in reversed(p):
            a = self.mul(a, y)^x
        return a


def trim(p):
    while p and p[-1] == 0:
        p.pop()
    return p


def add(p, q):
    return trim([(p[i] if i < len(p) else 0) ^ (q[i] if i < len(q) else 0)
                 for i in range(max(len(p), len(q)))])


def rem(k, p, q):
    v = list(p)
    a = k.inv(q[-1])
    while len(v) >= len(q):
        b = k.mul(v[-1], a)
        i = len(v)-len(q)
        for j, c in enumerate(q):
            v[i+j] ^= k.mul(b, c)
        trim(v)
    return v


def root_free(k, p):
    # p has prime degree in the supplied applications. Testing the
    # q^r-th power also rules out factors of degrees 2 through r-1.
    r = len(p)-1
    assert p[-1] == 1 and prime(r)
    z = [0, 1]
    for i in range(1, r*k.m+1):
        y = [0]*max(0, 2*len(z)-1)
        for j, t in enumerate(z):
            y[2*j] = k.mul(t, t)
        z = rem(k, y, p)
        if i == k.m:
            g, h = p, add(z, [0, 1])
            while h:
                g, h = h, rem(k, g, h)
            if len(g) != 1:
                return False
            if r == 3:
                return True
    return z == [0, 1]


def row(k, r, s, x, y):
    # For coefficients p_i in ascending order.
    h = (r-(2 << s)) % (k.q-1)
    return [k.power(x, i)^k.mul(k.power(y, h), k.power(x, r-i)) for i in range(r+1)]


def trial(k, r, s, rng):
    x, y = rng.randrange(2, k.q), rng.randrange(2, k.q)
    if x == y or k.mul(x, y) == 1:
        return
    w = k.mul(x^y, k.inv(1^k.mul(x, y)))
    c = k.power(w, (r-(2 << s)) % (k.q-1))
    a, b = row(k, r, s, x, y), row(k, r, s, y, x)
    p = [c]+[0]*(r-1)+[1]
    for j in range(1, r):
        for i in range(1, j):
            det = k.mul(a[i], b[j]) ^ k.mul(a[j], b[i])
            if not det:
                continue
            u = v = 0
            for z in range(r+1):
                if z == i or z == j:
                    continue
                if 0 < z < r:
                    p[z] = rng.randrange(k.q)
                u ^= k.mul(a[z], p[z])
                v ^= k.mul(b[z], p[z])
            t = k.inv(det)
            p[i] = k.mul(t, k.mul(u,b[j]) ^ k.mul(v,a[j]))
            p[j] = k.mul(t, k.mul(u,b[i]) ^ k.mul(v,a[i]))
            if root_free(k, p):
                return (r, k.m, s, k.f, x, y, *p[:-1])
            return


def cover():
    for m in [n for n in range(5, 143) if prime(n)]+[9, 27, 81]:
        for s in range(2, m-1):
            yield 3, m, s
    for m in range(3, 20):
        for s in range(2, m):
            yield 5, m, s
    for r in (7, 11, 19):
        for m in range(3, 13):
            for s in range(m):
                yield r, m, s


@functools.lru_cache(None)
def get_field(m, f):
    return K(m, f)


def find(key):
    r, m, s = key
    k = get_field(m, field_poly(m))
    rng = Random(1000000*r+1000*m+s)
    for _ in range(300):
        v = trial(k, r, s, rng)
        if v:
            return v
    return ('missing', *key)


if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor
    import sys
    with ProcessPoolExecutor(max_workers=8) as pool:
        writer = csv.writer(sys.stdout, lineterminator='\n')
        for v in pool.map(find, cover(), chunksize=4):
            if v[0] == 'missing':
                print(v, file=sys.stderr)
            writer.writerow(v)
