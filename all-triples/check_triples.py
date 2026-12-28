"""Independent rank and determinant checks for affine images of triples.

Run python3 check_triples.py with assertions enabled. No external libraries.
The degree-30 checks sample coefficients in two proper subfields.
"""
from collections import Counter
from itertools import combinations, product
from math import gcd

def field(n):
    """In F2[T]/p, return multiplication and powers of the primitive T."""
    p = {4: 0x13, 6: 0x43, 8: 0x11d, 30: 0x40000053}[n]
    N = (1 << n) - 1

    def mul(x, y):
        z = 0
        while y:
            if y & 1:
                z ^= x
            y >>= 1
            x <<= 1
            if x > N:
                x ^= p
        return z

    def power(i):
        z, x = 1, 2
        while i:
            if i & 1:
                z = mul(z, x)
            x = mul(x, x)
            i >>= 1
        return z

    # The class of T has order N, so all nonzero classes are units.
    d, r = N, 2
    assert power(N) == 1
    while d > 1:
        if d % r == 0:
            assert power(N // r) != 1
            while d % r == 0:
                d //= r
        r += 1
    return mul, power

def nullity(columns):
    pivots = [0] * len(columns)
    for z in columns:
        while z:
            i = z.bit_length() - 1
            if pivots[i]:
                z ^= pivots[i]
            else:
                pivots[i] = z
                break
    return pivots.count(0)

def terms(n, b, c, i=0, used=0, A=0, D=0):
    """All determinant terms of I + a_i T^b + d_i T^c, recording row masks."""
    if i == n:
        yield (A.bit_count(), D.bit_count()), A, D
        return
    for step in (0, b, c):
        bit = 1 << ((i + step) % n)
        if not used & bit:
            yield from terms(n, b, c, i+1, used | bit, A + ((step == b) << i),
                             D + ((step == c) << i))

def small(n):
    mul, power = field(n)
    N = (1 << n) - 1
    ex = [power(i) for i in range(N)]
    units = [u for u in range(n) if gcd(u, n) == 1]
    # L[e][a] is the binary matrix of a F^e in the polynomial basis.
    L = [[[mul(a, ex[(i << e) % N]) for i in range(n)] for a in range(N+1)]
         for e in range(n)]
    triples, classes = 0, 0
    for b, c in combinations(range(1, n), 2):
        triples += 1
        # Projective nonzero coefficient lists, and the zero map separately.
        def all_ranks(i, j):
            H = Counter({n: 1})
            for r, s in ((1, range(N+1)), (0, (1,))):
                for a in s:
                    head = [x ^ y for x,y in zip(L[0][r], L[i][a])]
                    for t in L[j]:
                        H[nullity([x ^ y for x,y in zip(head, t)])] += N
            H[0] += N  # Only the third coefficient nonzero.
            assert sum(H.values()) == (N+1)**3
            return H
        reference = all_ranks(b, c)
        # For the joint check, quotient the nonzero pairs by change x -> t x.
        count = N * ((1 << gcd(n,b,c)) - 1)
        classes += count
        det = list(terms(n,b,c))
        for u in units:
            i, j = u*b % n, u*c % n
            if u != 1:
                assert all_ranks(i, j) == reference
            # Twist a_i = a^(2^(ui)), d_i = d^(2^(ui)); det labels count
            # total b,c steps, i.e. monomials on the period lattice.
            masks = [sum(1 << (u*r % n) for r in range(n) if A >> r & 1)
                     for A in range(N+1)]
            H = Counter()
            # In log coordinates the gauge vector is (2^i-1,2^j-1).
            # Reduce the first log modulo g. Its stabilizer shifts the
            # second log by multiples of N gcd(g,2^j-1)/g = count/g.
            g = gcd(N,(1<<i)-1)
            assert count == N * gcd(g,(1<<j)-1)
            for A,D in product(range(g), range(count//g)):
                f = {}
                for label, U,V in det:
                    f[label] = f.get(label,0) ^ ex[(A*masks[U]+D*masks[V]) % N]
                assert set(f.values()) <= {0,1}
                kernel = nullity([x ^ y ^ z for x,y,z in
                                  zip(L[0][1], L[i][ex[A]], L[j][ex[D]])])
                assert (sum(f.values()) % 2 == 0) == (kernel > 0)
                H[tuple(sorted(k for k,v in f.items() if v)), kernel] += 1
            if u == 1:
                joint = H
            else:
                assert H == joint
    print(f'n={n}: {triples} supports containing 0, all {(N+1)**3} coefficient '
          f'lists per support, {classes} full-support gauge classes summed across '
          f'supports, {len(units)} unit multipliers. OK')

def large(m):
    n, b, c = 30, 2, 27
    mul, power = field(n)
    M, N = (1 << m) - 1, (1 << n) - 1
    if gcd(b,m) != 1:
        b,c = c,b
    assert gcd(b,m) == 1
    # Normalize to 1 + F^b + z F^c over the coefficient subfield.
    # Keep one z = T^(kN/M) per absolute Frobenius orbit.
    def orbit(k):
        return {(k << i) % M for i in range(m)}
    generator = power(N//M)
    ex = [1]
    for _ in range(1,M):
        ex.append(mul(ex[-1],generator))
    reps = [(k, len(orbit(k)), ex[k]) for k in range(M)
            if k == min(orbit(k))]
    # Two nonconstant edge products have these norm conjugacy classes.
    # The third product is 1. In characteristic two the sign is irrelevant.
    def edge(k,g):
        return min(orbit((k*(N//((1<<g)-1))) % M))
    # The tuples have period m. Record their entire m-row spectral
    # determinant, keeping the kernel computation in dimension 30.
    det = list(terms(m,b,c))
    units = [u for u in range(n) if gcd(u,n)==1]
    for u in units:
        i,j = b*u % n, c*u % n
        head = [(1 << r) ^ power((r << i) % N) for r in range(n)]
        tail = [power((r << j) % N) for r in range(n)]
        H = Counter()
        small_det = [(label, sum(1 << (u*r % m) for r in range(m) if D >> r & 1))
                     for label,_,D in det]
        for k,w,z in reps:
            f = {}
            for label, mask in small_det:
                f[label] = f.get(label,0) ^ ex[(k*mask) % M]
            assert set(f.values()) <= {0,1}
            spectral = tuple(sorted(label for label,v in f.items() if v))
            kernel = nullity([x ^ mul(z,y) for x,y in zip(head,tail)])
            H[spectral,edge(k,gcd(n,j)), edge(k,gcd(n,i-j)), kernel] += w
        if u == 1:
            joint = H
        else:
            assert H == joint
    assert sum(joint.values()) == M
    ranks = Counter()
    for (_,_,_,k),w in joint.items():
        ranks[k] += w
    print(f'n=30, S=(0,2,27), coefficients in F_(2^{m}), {M} gauge classes '
          f'({len(reps)} Frobenius orbits), {len(units)} unit multipliers, '
          f'{len(joint)} joint determinant/norm/nullity bins. OK')
    print('  Nullity frequencies per gauge class:', sorted(ranks.items()))

if __name__ == '__main__':
    for n in (4,6,8):
        small(n)
    for m in (10,15):
        large(m)
