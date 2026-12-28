"""Independent small-field test of the simultaneous-scaling theorem (Python 3.10+).

For each odd degree up to the bound, use a Walsh transform to count all
normalized squared sums. Check also the APN classification by directly
evaluating the difference at 1. For powers, every nonzero difference
reduces to this difference by scaling the inputs and outputs.
"""
from collections import Counter
from math import gcd
from sys import argv

# Primitive polynomials in low-bit-first binary notation. The search below
# accepts only a polynomial for which multiplication by Z cycles through
# all the nonzero elements in the quotient of degree n.
def powers(n):
    size = 1 << n
    for tail in range(3, size, 2):
        if tail.bit_count() % 2:
            continue
        modulus = size | tail
        cycle = [1]
        x = 2
        while x != 1:
            cycle.append(x)
            x <<= 1
            if x >= size:
                x ^= modulus
        if len(cycle) == size-1:
            return cycle
    raise ValueError(n)


def transform(values):
    step = 1
    n = len(values)
    while step < n:
        for start in range(0, n, step*2):
            for i in range(start, start+step):
                x, y = values[i], values[i+step]
                values[i], values[i+step] = x+y, x-y
        step *= 2


def canonical_orbit(n, a, b):
    # Both signs and exchanging the two variables preserve the distribution.
    def absolute(j):
        return min(j % n, -j % n)
    return min(tuple(sorted((absolute(r*a), absolute(r*b))))
               for r in range(1, n) if gcd(r, n) == 1)


def check(n):
    size = 1 << n
    exp = powers(n)
    signatures = {}
    checks = 0
    for a in range(n//2+1):
        for b in range(a, n//2+1):
            f = [0]*size
            for i in range(size-1):
                f[exp[(i*((1 << a)+1)) % (size-1)]] = exp[(i*((1 << b)+1)) % (size-1)]
            differences = {f[i] ^ f[i+1] for i in range(0, size, 2)}
            apn = len(differences) == size//2
            expected = (gcd(a, n) == 1 or gcd(b, n) == 1) and (
                a == 0 or b == 0 or min((b-3*a) % n, (b+3*a) % n,
                                        (a-3*b) % n, (a+3*b) % n) == 0)
            if apn != expected:
                raise ValueError(('classification', n, a, b))
            if gcd(a-b, n) != 1 or gcd(a+b, n) != 1:
                continue
            # The low bit is a nonzero binary functional, hence Tr(beta*x)
            # for some nonzero beta. Input scaling normalizes beta to 1.
            values = [1-2*(x & 1) for x in f]
            transform(values)
            counts = Counter(x*x for x in values)
            counts[0] -= 1  # zero coefficient of the input character
            fourth = sum(x*x*c for x, c in counts.items())
            if apn != (size**4+(size-1)*fourth == size**2*(3*size**2-2*size)):
                raise ValueError(('fourth moment', n, a, b))
            orbit = canonical_orbit(n, a, b)
            if counts != signatures.setdefault(orbit, counts):
                raise ValueError(('scaling', n, a, b, counts, signatures[orbit]))
            checks += 1
    print(f'n={n:2}  checked {checks:2} normalized spectra in {len(signatures)} orbits')


if __name__ == '__main__':
    maximum = int(argv[1]) if len(argv)>1 else 15
    for n in range(3, maximum+1, 2):
        check(n)

