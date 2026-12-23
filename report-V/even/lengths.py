"""Remaining even dimensions after the two special kernels and half-degree test."""
from math import gcd

def pairs():
    for n in range(6,1024,2):
        m = n//2
        possible = {2, (m+1)//2, m-1} if m%2 else {2}
        for t in range(3,n):
            if gcd(t-1,n)==1 and gcd(t,n)<=2 and t%m in possible:
                yield n,t

if __name__ == '__main__':
    for n,t in pairs():
        print(n,t)
