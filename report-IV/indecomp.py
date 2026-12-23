"""Check absolute compositional indecomposability of G_{2m+1}.

Usage: python3 indecomp.py [largest_m]   (default 1023).
Polynomials over F_2 are integers whose bit i is the coefficient of Y^i.
"""
import sys


def reversed_coefficients(f, width):
    """Reverse the lowest width bits."""
    return int(format(f & ((1 << width) - 1), f'0{width}b')[::-1], 2)


def product(f, g):
    value = 0
    while g:
        value ^= f << ((g & -g).bit_length() - 1)
        g &= g - 1
    return value


def power_mod(f, e, width):
    """Truncated power modulo Y^width."""
    mask = (1 << width) - 1
    z = 1
    while e:
        if e & 1:
            z = product(z, f) & mask
        e >>= 1
        if e:
            f = product(f, f) & mask
    return z


def divide(f, g):
    """Polynomial long division over F_2."""
    q = 0
    while f.bit_length() >= g.bit_length():
        shift = f.bit_length() - g.bit_length()
        f ^= g << shift
        q |= 1 << shift
    return q, f


def decomposition(f, b):
    """Return (U,V) with f=U(V), deg V=b, V(0)=0, or None."""
    m = f.bit_length() - 1
    assert m % b == 0 and m % 2 == 1 and 1 < b < m
    a = m // b
    # Reverse the leading b coefficients. In Fbar_2[Y]/Y^b,
    # f_rev = V_rev^a and every unit with constant 1 has order dividing B.
    B = 1 << (b - 1).bit_length()
    rev = reversed_coefficients(f >> (m + 1 - b), b)
    v_rev = power_mod(rev, pow(a, -1, B), b)
    v = reversed_coefficients(v_rev, b + 1)
    assert v.bit_length() == b + 1 and not (v & 1)
    # Expand in base V. Exactly the constant remainders give a composition.
    u, h, i = 0, f, 0
    while h:
        h, r = divide(h, v)
        if r > 1:
            return None
        u |= r << i
        i += 1
    assert u.bit_length() == a + 1
    return u, v


def scan(limit):
    count, attempts, hits = 0, 0, 0
    # G_0=0 and G_1=1. Both x and x+1 solve Z^2+Z+Y=0.
    prev, g = 0, 1
    for d in range(1, 2 * limit + 2):
        if d >= 11 and d % 4 == 3:
            m = (d - 1) // 2
            assert g.bit_length() == m + 1
            count += 1
            for b in range(3, m // 3 + 1, 2):
                if m % b:
                    continue
                attempts += 1
                factors = decomposition(g, b)
                if factors is not None:
                    hits += 1
                    u, v = factors
                    print(f'm={m} b={b} U={u:#x} V={v:#x}')
        prev, g = g, g ^ (prev << 1)
    print(f'Odd m from 5 through {limit}: {count} polynomials, '
          f'{attempts} ordered degree splits, {hits} decompositions.')


if __name__ == '__main__':
    scan(int(sys.argv[1]) if len(sys.argv) > 1 else 1023)
