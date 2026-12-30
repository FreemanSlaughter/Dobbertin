"""Verify small quartic norm cases by direct subfield derivatives.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / 'projections'))
from fields import mod, irreducible

class Field:
    def __init__(self,n):
        self.size = 1 << n
        self.f = next(f for f in range(self.size+1,2*self.size,2) if irreducible(f))

    def mul(self,x,y):
        z = 0
        while y:
            bit = y & -y
            z ^= x << (bit.bit_length()-1)
            y -= bit
        return mod(z,self.f)

    def power(self,x,d):
        if not x:
            return 0
        z = 1
        d %= self.size-1
        while d:
            if d&1:
                z = self.mul(z,x)
            d >>= 1
            x = self.mul(x,x)
        return z

    def collision(self,d):
        seen = {}
        for x in range(0,self.size,2):
            b = self.power(x,d) ^ self.power(x+1,d)
            if b in seen:
                return seen[b],x
            seen[b] = x
        return None


def run():
    print('a A field_degree modulus x y')
    for a in range(2,12,2):
        s = 1 << a
        fields = [(n,Field(n)) for n in [a,2*a]]
        for A in range(s-1):
            d = A*(1+s+s*s+s**3)-1
            if A == 1 or gcd(d,(1<<(4*a))-1) != 3:
                continue
            for n,F in fields:
                got = F.collision(d)
                if got is not None:
                    x,y = got
                    assert x ^ y > 1
                    assert F.power(x,d)^F.power(x+1,d) == F.power(y,d)^F.power(y+1,d)
                    print(a,A,n,F.f,x,y)
                    break
            else:
                raise AssertionError((a,A))

if __name__ == '__main__':
    if not __debug__:
        raise ValueError('Please enable assertions')
    run()
