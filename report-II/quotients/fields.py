"""Find binary irreducibles of the form X^n + p(X), with low-degree p."""
import sys

squares = [sum(((i >> j) & 1) << (2*j) for j in range(8)) for i in range(256)]
def square(x):
    y = 0
    for i in range(0, x.bit_length(), 8):
        y |= squares[(x >> i)&255] << (2*i)
    return y

def gcd(a, b):
    while a and b:
        if a < b:
            a,b = b,a
        a ^= b << (a.bit_length() - b.bit_length())
    return a|b

def irreducible(p,n):
    # Rule out every possible irreducible factor of degree <= n/2.
    P = (1 << n) | p
    h = [i for i in range(p.bit_length()) if p >> i & 1]
    if p >= 1 << n: return False
    x = 2
    for _ in range(n//2):
        x = square(x)
        while x >> n:
            y = x >> n
            x &= (1 << n) - 1
            for i in h: x ^= y << i
        if gcd(x^2,P) != 1: return False
    return True

if __name__ == '__main__':
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
        for p in range(3,1<<min(32,n),2):
            if p.bit_count() % 2 == 0 and irreducible(p,n):
                print(n,p, flush=True)
                break
        else: raise RuntimeError(n)
