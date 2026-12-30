from extemp import data
from parity import conv
from collections import Counter
def reduced(n,name):
    d,L,E=data(n,name)
    M=(1<<n)-1; k=n//2
    e=lambda j:(-d*j)%M
    shift=1 if name==1 else (-k)%n if name==2 else pow(4,-1,n)
    def word(j):
        b=e(j)
        S=''.join(str(((j>>((shift*i)%n))&1)+2*((b>>((shift*i)%n))&1)) for i in range(n))
        rotations=[S[i:]+S[:i] for i in range(n)]
        flip=lambda s:s
        return min(rotations,key=lambda s:(min(next((t for t in range(n%l,n,l) if all(s[i]==s[i+l] for i in range(t,n-l))),n) for l in [2,4,6,8]),s))
    T=set()
    for x in E:
        for y in E:
            if y<x:
                z=(x+y)%M
                if z in T:T.remove(z)
                else:T.add(z)
    best=[]
    for x in conv(E,T,M):
        j=M-x
        c=j.bit_count()+e(j).bit_count()
        if c>k+2 or j!=min((j<<i)%M for i in range(n)):continue
        if name==2 and n%4==3 and c>k+1:continue
        if name==1 and c>k+1:continue
        best.append((c,j,word(j)))
    print('family',name,n,len(best),*sorted(best)[:12],flush=True)
if __name__=='__main__':
 for name in [1,2]:
    for n in range(9,20,2):reduced(n,name)
