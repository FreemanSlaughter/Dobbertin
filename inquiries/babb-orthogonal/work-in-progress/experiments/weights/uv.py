from state import A,B,hi
from itertools import product
from triple import xor, bits, mul

def step(v,c):
    a,b,d,e=v; w,x,y,z=c
    if (a+w)%2==0:return b+x,d+y,e+z,(a+w)//2

def compress():
    U=list(product(*(range(1,h+1) for h in hi)))
    idx={v:i for i,v in enumerate(U)}
    def project(poly):
        return [xor(1<<idx[r] for c in poly if (r:=step(v,c))) for v in U]
    J,K=map(project,(A,B))
    V=[1<<i for i in range(len(U))]
    for k in range(1,100):
        piv={}
        for x in mul(V,J)+mul(V,K):
            while x:
                top=x.bit_length()-1
                if top not in piv:piv[top]=x;break
                x^=piv[top]
        print(k,len(piv),len(V))
        if len(piv)==len(V):break
        V=list(piv.values())
    def coords(x):
        s=0
        while x:
            i=x.bit_length()-1
            s|=1<<list(piv).index(i)
            x^=piv[i]
        return s
    Z=list(piv.values())
    W=[[coords(x) for x in mul(Z,G)] for G in (J,K)]
    for w in W:print(sum(map(int.bit_count,w)),max(map(int.bit_count,w)))
    return U,J,K,Z,W
if __name__=='__main__': compress()
