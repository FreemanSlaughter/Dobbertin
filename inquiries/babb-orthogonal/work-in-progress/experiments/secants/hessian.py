from minors import *
from random import Random
random = Random(0)
def mul(x,y,p=0x11d):
    z=0
    while y:
        if y&1:z^=x
        y>>=1;x<<=1
        if x&256:x^=p
    return z
def inv(x):
    if not x:raise ValueError
    y=x
    for i in range(6):y=mul(mul(y,y),x)
    return mul(y,y)
def dot(a,b):
    y=0
    for x,z in zip(a,b):
        if x:y^=z
    return y
def hv(a,c):
    return tuple(dot(c,a[i:]) for i in range(len(a)))
def solve(A,b,c):
    r=len(A)-1
    a=hv(A,c)
    H=[None]*(r-1)+[0,1]
    H[r-2]=0
    for i in reversed(range(r-2)):
        v=0
        for j in range(i+1,r+1):
            if c[j-i-1]:v^=mul(A[i]^A[j]^a[i+1],H[j])
        H[i]=mul(v,inv(a[i+1]))
    return hv(H,c)
def good(b):
    c=mu(b);r=len(b)-1
    for _ in range(10):
        h=[0]+[random.randrange(1,256) for i in range(r-2)]+[0,1]
        H=hv(h,b)
        a=solve(H,b,c)
        if a[0]:return True
    return False
if __name__=='__main__':
    for n in range(4,11):
        print(n,[ ''.join(map(str,b)) for b in ((1,0)+x for x in product(range(2),repeat=n-2)) if not good(b)])
