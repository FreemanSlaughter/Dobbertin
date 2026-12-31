from long import *
from itertools import combinations
def tracepick(raw,b=26,length=99):
    A,succ,ix=reductions(3,raw)
    def tb(X):
        return int.from_bytes(b''.join(y.to_bytes(width,'little') for y in X),'little')
    width=(len(A)+7)//8
    at=[[] for i in range(len(A))]
    for i,row in enumerate(A):
        for j in row:at[j].append(i)
    W=[1<<i for i in range(len(A))]
    block=[]
    for j in range(1+length-b):
        block.append(tb(W))
        W=[xor(W[x] for x in row) for row in at]
    @lru_cache(None)
    def path(x,j):
        if not j: return 1<<ix[x]
        return xor(path(y,j-1) for y in succ(x))
    def vector(s):
        assert sum(s)<16
        z=tb(path((plus(c,s),v,w),b) for c,v,w in ix)
        return sum(((x&z).bit_count()&1)<<i for i,x in enumerate(block))
    return vector
if __name__=='__main__':
    b=26
    v=tracepick(False)
    w=tracepick(True)
    everything=(1<<74)-1
    good=sum(1<<i for i in range(74) if (i+b)%3)
    done=0
    piv={}
    terms=[]
    for s in combinations(range(1,13),3):
        if sum(s)>=16:continue
        z=(v(s)^w(s))&good
        if z:
            print(s,bin(z)[2:].zfill(74),z.bit_count(),'sum', (done|z).bit_count())
            done|=z
            h=1<<len(terms)
            terms.append(s)
            while z:
                i=z.bit_length()
                if i not in piv:
                    piv[i]=z,h;break
                q,p=piv[i];z^=q;h^=p
            a=good;t=0
            while a and a.bit_length() in piv:
                q,p=piv[a.bit_length()];a^=q;t^=p
            if not a:
                print('COVER', [terms[i] for i in bits(t)])
                break
    print('total',done.bit_count(),good.bit_count(),len(piv))
