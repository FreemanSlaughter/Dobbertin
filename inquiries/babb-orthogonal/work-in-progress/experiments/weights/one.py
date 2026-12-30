from general import *
def words(n):
    M=(1<<n)-1
    for j in range(1,M//13+1,3):
        e=(M-13*j)//3
        if j.bit_count()+e.bit_count()!=n//2+1:continue
        s=''.join(str(((j>>i)&1)+2*((e>>i)&1)) for i in range(n))
        yield j,s
def traces(M,base=15,cap=2,r=168):
    L=[(j,prod(M,p,cap,mod=4)) for j,p in words(base)]
    print('prefixes',base,len(L),sum(map(lambda z:len(z[1]),L)))
    A=None
    V=set()
    for j,m in L:V.update(i for i,_,_ in m)
    A={(i,i,0):1 for i in {j for _,m in L for i,j,c in m}}
    values=defaultdict(int)
    for k in range(4+r+1):
        if k%20==0:print('k',k,len(A),flush=True)
        if k==4:P=A
        if k==4+r:
            print('same',A==P)
            if A==P:break
        for j,X in L:
            z=sum(v*A.get((b,a,cap-c),0) for (a,b,c),v in X.items())%4
            assert z in (0,2)
            if z==2:values[j]|=1<<k
        A=prod(M,'20',cap,A,mod=4)
    target=(1<<(r+4))-1
    sofar=0
    J=[]
    while sofar!=target:
        j=max(values,key=lambda j:(values[j]|sofar).bit_count())
        if sofar==(sofar|values[j]):break
        sofar|=values[j];J.append(j)
    print('greedy',J,'remaining',[base+2*k for k in range(4+r) if not (sofar>>k)&1],flush=True)
    print('lengths',[(j,v.bit_count()) for j,v in values.items()])
if __name__=='__main__':
 M=triple(1,2)
 traces(M,15)
