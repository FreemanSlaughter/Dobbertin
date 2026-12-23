"""Check the even-degree reduction and each remaining derivative collision."""
import csv
from itertools import zip_longest
from lengths import pairs

SPREAD = tuple(sum(((i>>j)&1)<<(2*j) for j in range(8)).to_bytes(2,'little')
               for i in range(256))

def coprime(x,y):
    while y:
        if x.bit_length()<y.bit_length():
            x,y=y,x
        if not y:
            break
        x ^= y << (x.bit_length()-y.bit_length())
    return x==1

def field(n,p):
    assert 0 < p < (1<<n)
    poly = p | (1<<n)
    offsets = tuple(j for j in range(p.bit_length()) if p>>j&1)
    mask = (1<<n)-1
    def reduce(z):
        while z>mask:
            high = z>>n
            z &= mask
            for j in offsets:
                z ^= high<<j
        return z
    def square(x):
        return reduce(int.from_bytes(b''.join(SPREAD[b] for b in
                                x.to_bytes((n+7)//8,'little')),'little'))
    def mul(x,y):
        z = 0
        while y:
            z ^= x<<((y&-y).bit_length()-1)
            y &= y-1
        return reduce(z)
    # The irreducible factors have degrees dividing n, and no such
    # degree can be a proper divisor. The polynomial has degree n.
    x = 2
    for i in range(1,n+1):
        x = square(x)
        if i<n and n%i==0:
            assert coprime(x^2,poly)
    assert x==2
    return square,mul

def verify():
    count = 0
    seen = set()
    with open('even.csv') as f:
        for expected,row in zip_longest(pairs(),csv.reader(f)):
            assert expected is not None and row is not None and len(row)==5
            n,p,t,x = map(int,row[:4])
            y = int(row[4],16)
            assert (n,t)==expected
            assert 1<x<1<<n and 1<y<1<<n and (x^y)>1
            square,mul = field(n,p)
            a,b = x,y
            for _ in range(t):
                a,b = square(a),square(b)
            assert mul(a^x,square(y)^y)==mul(b^y,square(x)^x)
            seen.add(n)
            count += 1
    print(count,'even collisions verified across',len(seen),'dimensions through 1022')

if __name__ == '__main__':
    if not __debug__:
        raise SystemExit("Use Python without -O.")
    verify()
