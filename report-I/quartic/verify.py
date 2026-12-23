"""Verify weight-four witnesses in the documented dimensions."""
import csv
import sys
import math
from fields import irreducible, square

def require(ok,*args):
    if not ok:
        raise ValueError(args)

def make_derivative(n,p):
    require(irreducible(p,n), 'field', n,p)
    q = 1 << n
    mask = q-1
    terms = [i for i in range(p.bit_length()) if p >> i & 1]
    def reduce_poly(t):
        while t >= q:
            h = t >> n
            t &= mask
            for i in terms:
                t ^= h << i
        return t
    def mul(a,b):
        t = 0
        while b:
            if b&1:
                t ^= a
            b >>= 1
            a <<= 1
        return reduce_poly(t)
    def derivative(z,i,j,k):
        v = z
        A = z
        B = z^1
        for r in range(1,k+1):
            v = reduce_poly(square(v))
            if r in (i,j,k):
                A = mul(A,v)
                B = mul(B,v^1)
        return A^B
    return derivative

def check(n,fields,rows):
    mask = (1<<n)-1
    derivatives = {}
    expected = set()
    for k in range(3,n):
        for j in range(2,k):
            for i in range(1,j):
                d = 1 + (1<<i) + (1<<j) + (1<<k)
                if d == min((d << r) % mask for r in range(n)):
                    if d == 57 and n%3:
                        continue
                    expected.add((i,j,k))
    # Burnside formula for weight-four binary necklaces.
    orbits = math.comb(n,4)
    if n%2==0:
        orbits += math.comb(n//2,2)
    if n%4==0:
        orbits += 2*(n//4)
    require(len(expected) + bool(n%3) == orbits//n,'orbit count',n)
    count = len(expected)
    for r,m,t,i,j,k,x,y,_ in rows:
        require(n == r and m>1 and n%m==0 and fields[m]==t, 'subfield',n,m,t)
        if m not in derivatives:
            derivatives[m] = make_derivative(m,t)
        derivative = derivatives[m]
        q = 1 << m
        require((i,j,k) in expected, 'orbit', n,i,j,k)
        expected.remove((i,j,k))
        require(0 <= x < q and 0 <= y < q and (x^y)>1, 'bad inputs', n,i,j,k)
        require(derivative(x,i,j,k)==derivative(y,i,j,k), 'not a collision', n,i,j,k)
    require(not expected, 'missing orbits',n,len(expected))
    print('n =',n,'verified',count,'collisions and',int(bool(n%3)),'known Kasami orbit')
    return count

if __name__ == '__main__':
    odd, even = (43,48) if len(sys.argv)==1 else map(int,sys.argv[1:])
    require(odd in range(35,44,2) and even in range(36,49,2),'bad upper limit')
    fields = {2:3}
    for filename in ('fields.dat','even.dat'):
        with open(filename) as src:
            fields.update(tuple(map(int,r.split())) for r in src)
    with open('witnesses.csv') as src:
        rows = [[int(r[0])]+list(map(int,r)) for r in list(csv.reader(src))[1:]]
    with open('even.csv') as src:
        rows.extend(list(map(int,r)) for r in list(csv.reader(src))[1:])
    require(all(r[0] in range(35,44,2) or r[0] in range(36,49,2) for r in rows),
            'dimension outside interval')
    dimensions = sorted(list(range(35,odd+1,2))+list(range(36,even+1,2)))
    print('Total direct witnesses',sum(check(n,fields,(r for r in rows if r[0]==n))
                                       for n in dimensions))
