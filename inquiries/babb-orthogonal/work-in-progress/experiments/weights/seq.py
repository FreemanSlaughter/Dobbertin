from filter import *
def letters(E):
    M=[defaultdict(list) for _ in range(4)]
    for i,j,x,w in E:M[x][i].append((j,w))
    return M
def productseq(M,w,A=None):
    if A is None:A=Counter({(i,i,0):1 for i in M[int(w[0])]})
    for s in w:
        B=Counter()
        for (i,u,c),v in A.items():
            for j,a in M[int(s)].get(u,()):
                if a+c<=2:B[i,j,c+a]+=v
        A=B
    return A
def test(M,w):
    A=productseq(M,w)
    for k in range(70):
        print(w,k,len(A),sum(A.values()),sum(v for (i,j,c),v in A.items() if i==j and c==2),flush=True)
        B=productseq(M,'2100',A)
        if A==B: print('stable');break
        A=B
if __name__=='__main__':
    E=prune(allmoves())
    M=letters(E)
    for p in ('121020100','121020202020100'):test(M,p)
