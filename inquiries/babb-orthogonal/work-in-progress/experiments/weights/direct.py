from math import gcd

def field(n):
    M=(1<<n)-1
    for s in range(1,M,2):
        mod=s+M+1
        z=1
        p=[]
        for i in range(M):
            p.append(z)
            z*=2
            if z>M:z^=mod
            if z==1:break
        if len(p)==M and z==1:
            idx=[0]*(M+1)
            for i,x in enumerate(p):
                idx[x]=i
            return mod,p,idx

def test(n):
    mod,p,idx=field(n);M=len(p)
    k=n//2
    q=M+1
    r=n//4
    D=[13*pow(3,-1,M)%M, (3<<(k-1))-1,(1<<(2*r+1))-(1<<(r+1))+1]
    witnesses=[]
    for d in D:
        y=[0]+[p[(idx[a]*d)%M] for a in range(1,q)]
        e={}
        for x in range(0,q,2):
            v=y[x]^y[x+1]
            if v in e:
                witnesses.append((e[v],x))
                break
            e[v]=x
        else:witnesses.append(None)
    if n<=11:
        d=D[0]
        thirds=[0]+[p[(idx[a]*pow(3,-1,M))%M] for a in range(1,q)]
        v=[0]+[p[(idx[a]*d)%M] for a in range(1,q)]
        H=[0]*q
        for a in range(1,q):
            for t in (7,9,10,11,12,13,14,16):H[a]^=p[(t*idx[thirds[a]])%M]
        s=0
        for x in range(1,q):
            dx=v[x]^1
            for y in range(1,q):
                z=x^y^1
                if H[z] and dx==v[y]^v[z]:
                    s^=p[(idx[thirds[x]]+2*idx[thirds[y]]+idx[H[z]])%M]
    else:s='-'
    print(n,mod,witnesses,s,flush=True)
if __name__=='__main__':
    for n in range(3,20,2): test(n)
