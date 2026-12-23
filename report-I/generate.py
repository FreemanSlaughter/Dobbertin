"""Select odd coefficients. Verification does not depend on the selection method."""
from audit import check
from multiprocessing import Pool
from random import Random

def find(pair):
    n,a=pair
    rng=Random(n*1024+a)
    for _ in range(256):
        k=rng.randrange(1,(1<<n)-1)
        if check((n,a,k)):
            return n,a,k
    raise RuntimeError(pair)
if __name__=='__main__':
    with Pool(4) as pool:
        for row in pool.imap(find,[(n,a) for n in [257,509] for a in range(1,(n+1)//2)]):
            print(*row,sep=',',flush=True)
