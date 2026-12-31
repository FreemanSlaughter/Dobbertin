"""Arithmetic certificates for the Niho elimination. No CAS required."""


class Poly(frozenset):
    """Sparse monomials of F2[r,a,b,c], lexicographic order."""
    def __add__(self, other):
        return Poly(self ^ cast(other))

    __radd__ = __add__

    def __mul__(self, other):
        other = cast(other)
        result = set()
        for x in self:
            for y in other:
                result.symmetric_difference_update([tuple(i+j for i, j in zip(x, y))])
        return Poly(result)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n == 0:
            return cast(1)
        if n & 1:
            return self * (self**(n-1))
        return Poly(tuple(2*i for i in x) for x in self**(n//2))

    def __floordiv__(self, d):
        t = self
        head = max(d)
        q = cast(0)
        while t:
            u = tuple(i-j for i, j in zip(max(t), head))
            assert min(u) >= 0
            term = Poly([u])
            q += term
            t += term*d
        assert q*d == self
        return q

    def deg(self):
        return max(self)[0] if self else -1


def cast(o):
    if isinstance(o, Poly):
        return o
    assert o in (0, 1)
    return Poly([(0, 0, 0, 0)]) if o else Poly()


r, a, b, c = (Poly([tuple(int(i == j) for i in range(4))]) for j in range(4))
U = (1+c)*r**2+c
N = a*r**2*U+b*r*(r**2+U)
L = b*(r**2+U**2)+U*(a*r+U)
V = a*r*L+(a+1)*N
Z = V+N
D = r**2*(r+1)**4*U**2*(a*(c+1)*r+c)
A = (((r**2+U)*(N//r)*L+V**2)*V**2)//D
B = (((Z+r*N)*L+V**2)**2)//D
T = (A+B)//L
E = a*(c+1)*r+c
K = (b+1)*(c+1)*r**2+b*c+b+c
J = a*(b+1)*((c+1)*r**2+c)+b*r
I = a*(b+1)**2*(c+1)*r**3+b*(b+1)*c*(r**2+1)+a*(b*b*(c+1)+c)*r
H = V//(r*(r+1))


class Field:
    """A small binary field and polynomials over it, low coefficient first."""
    def __init__(self, n, modulus):
        q = 1 << n
        self.q = q
        self.n = n
        self.log = [-1]*q
        self.exp = []
        x = 1
        for i in range(q-1):
            assert self.log[x] == -1
            self.log[x] = i
            self.exp.append(x)
            x *= 2
            if x >= q:
                x ^= modulus
        # Every nonzero element of the binary quotient is a unit.
        assert x == 1 and len(set(self.exp)) == q-1
        self.exp *= 2

    def mul(self, x, y):
        return self.exp[self.log[x]+self.log[y]] if x and y else 0

    def inv(self, x):
        assert x
        return self.exp[self.q-1-self.log[x]]

    def power(self, x, i):
        if not x:
            return int(i == 0)
        return self.exp[(self.log[x]*i) % (self.q-1)]

    def at(self, poly, abc):
        f = [0]*(poly.deg()+1)
        for i, *m in poly:
            x = 1
            for val, k in zip(abc, m):
                x = self.mul(x, self.power(val, k))
            f[i] ^= x
        return trim(f)

    def add(self, f, g):
        if len(f) < len(g):
            f, g = g, f
        h = list(f)
        for i, y in enumerate(g):
            h[i] ^= y
        return trim(h)

    def scale(self, f, a):
        return [self.mul(x, a) for x in f] if a else []

    def times(self, f, g):
        h = [0]*(len(f)+len(g)-1)
        for i, x in enumerate(f):
            if x:
                for j, y in enumerate(g):
                    h[i+j] ^= self.mul(x, y)
        return trim(h)

    def div(self, f, g):
        h = list(f)
        out = [0]*(len(h)-len(g)+1)
        a = self.inv(g[-1])
        while len(h) >= len(g):
            i = len(h)-len(g)
            z = out[i] = self.mul(h[-1], a)
            for j, y in enumerate(g):
                h[i+j] ^= self.mul(z, y)
            trim(h)
        return out, h

    def gcd(self, f, g):
        while g:
            f, g = g, self.div(f, g)[1]
        return self.scale(f, self.inv(f[-1])) if f else []

    def inverse(self, f, modulus):
        x, y = [1], []
        while modulus:
            q, rem = self.div(f, modulus)
            x, y = y, self.add(x, self.times(y, q))
            f, modulus = modulus, rem
        if len(f) != 1:
            raise ZeroDivisionError
        return self.scale(x, self.inv(f[0]))


def trim(f):
    while f and not f[-1]:
        f.pop()
    return f


def derivative(f):
    return trim([x if i % 2 else 0 for i, x in enumerate(f) if i])


def check():
    assert A == I*H**2 and B == E*(K*J)**2
    assert (A.deg(), B.deg(), (A+B).deg(), L.deg(), N.deg()) == (9, 9, 8, 4, 4)
    assert (I.deg(), H.deg(), E.deg(), K.deg(), J.deg()) == (3, 3, 1, 2, 2)
    f = Field(5, 0b100101)
    abc = (2, 3, 4)
    def spec(p):
        v = f.at(p, abc)
        assert len(v) == p.deg()+1
        return v
    for p, q in [(A, B), (I, H), (K, J), (K*J, E), (L, (r+1)*N)]:
        assert f.gcd(spec(p), spec(q)) == [1]
    for p in (I, H, J, A+B):
        assert f.gcd(spec(p), derivative(spec(p))) == [1]
    assert not derivative(spec(K))
    # Trace of multiplication by ((A+B)/L)*(1+r)*N/B modulo L.
    l, den = spec(L), spec(B)
    num = spec(T*(1+r)*N)
    w = f.times(num, f.inverse(den, l))
    trace = f.mul(num[-1], f.inv(den[-1]))
    for i in range(4):
        rem = f.div([0]*i+w, l)[1]
        if len(rem) > i:
            trace ^= rem[i]
    assert trace
    return trace


if __name__ == '__main__':
    print(check())
