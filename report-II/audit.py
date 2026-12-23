"""Independent coefficient computation using the binomial parity of M-c.
For each ordered mask c, (x & c)==0 iff (x & c) is zero.
Use the symmetry i-j by rotating each k rather than the mask.
"""
from pathlib import Path
from multiprocessing import Pool

def check(row):
    n,a,k=row
    m=(1<<n)-1
    s=1<<a
    # Geometric sum gives inverse of s-1 in the Mersenne ring.
    e=m-sum(1<<(a*i%n) for i in range(pow(a,-1,n)))
    assert (e*(s-1)+1)%m==0
    shifts=[(k<<i)%m for i in range(n)]
    total=0
    for d in range(n):
        c=((1+s)*(1+(1<<d)))%m
        for u in (1,e):
            for v in (s,1+s-e):
                offset=(u+(v<<d))%m
                total+=sum(1 for z in shifts if ((z-offset if z>=offset else z-offset+m)&c)==0)
    return total%2

if __name__=='__main__':
    rows=[tuple(map(int,row.split(','))) for row in Path(__file__).with_name('progressions.csv').read_text().splitlines()]
    assert [(n,a) for n,a,k in rows]==[(n,a) for n in [257,509] for a in range(1,(n+1)//2)]
    with Pool(4) as pool:
        assert all(pool.map(check,rows))
    print('Independent audit passed.')
