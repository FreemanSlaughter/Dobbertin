from collections import Counter
def bitset(a):return sum(1<<x for x in a)
def conv(a,b,M):
    B=bitset(b);D=0
    for h in a:D^=B<<h
    D=(D>>M)^(D&((1<<M)-1))
    J=D.to_bytes((M+7)//8,'little')
    for i,j in enumerate(J):
        while j:
            t=j&-j;j^=t;yield t.bit_length()-1+8*i
def count(n,d):
    M=(1<<n)-1
    k=n//2
    e=lambda j:(-j*d)%M
    c=lambda j:j.bit_count()+e(j).bit_count()
    E0=[i for i in range(1,M) if c(i)==k+1]
    E1=[i for i in range(1,M) if c(i)==k+2]
    mate=set()
    for x in E0:
        for y in E0:
            if y>=x:break
            v=(x+y)%M
            if v in mate:mate.remove(v)
            else:mate.add(v)
    E=set(conv(E0,mate,M))
    pair=set(conv(E0,E1,M))
    L=lambda j: e(j).bit_count()
    hi=lambda T:Counter(c((-j)%M)-k-1 for j in T)
    return len(E0),len(E1),sorted(hi(E).items())[:4],sorted(hi(pair).items())[:4],[(j,L(j)) for j in E0 if M-j in E][:5]
if __name__=='__main__':
 for n in range(9,20,2):
    M=(1<<n)-1;k=n//2;u=n//4
    D=[13*pow(3,-1,M)%M,(3<<(k-1))-1,(1<<(2*u+1))-(1<<(u+1))+1, (1<<k)+3]
    for d in D:
        print(n,d,count(n,d),flush=True)
