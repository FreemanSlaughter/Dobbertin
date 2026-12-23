"""Independent small-case check using direct coefficient masks and all odd frequencies."""
from itertools import product


def coefficient(j,m,l,r):
    q = 1<<m
    h = 1<<l
    # z^(1-r)*(1+z)^(q-h-2) plus its image under z -> 1/z
    e = (r+j-1)%(q+1)
    f = (r-j-1)%(q+1)
    mask = q-h-2
    return ((e & mask) == e) ^ ((f & mask) == f)


def passes(m,l,r):
    q=1<<m
    for k in range(1,q//2,2):
        e = sum(coefficient(k<<i,m,l,r) for i in range(m))
        if e%2!=(m+1)%2:
            return False
    return True


for m,l in product(range(5,15),range(2,7)):
    if m<=2*l or not(m%2 or l%2):
        continue
    q,h=1<<m,1<<l
    candidates=[r for r in range(-h//2,(q-h)//2) if passes(m,l,r)]
    predicted=([-1,2] if l==2 else ([0] if l%2 else [-1])) if m%2 else [-h//2,-1,0,q//2-h]
    if m==2*l+1 and l>=3:
        predicted.append((q+(-1)**(l+1)*h-1-3*(h+1))//6)
    print(m,l,candidates)
    assert candidates==predicted
