from explore import *
from itertools import permutations

def f_to_b(f):
    m=f[0]
    out=[-m-2*sum(f[1:])]
    for x in f[1:]:
        out.append(out[-1]+x)
    return tuple(out)
def mu(b):
    n=len(b)
    c=[1]
    for i in range(1,n):
        c.append(sum(c[j]*b[i-j] for j in range(i))%2)
    return c

def det(A):
    d=1;n=len(A);sg=1
    for k in range(n-1):
        i=next((i for i in range(k,n) if A[i][k]),None)
        if i==None:return 0
        if i!=k:A[i],A[k]=A[k],A[i];sg*=-1
        for i in range(k+1,n):
            for j in range(k+1,n):A[i][j]=(A[i][j]*A[k][k]-A[i][k]*A[k][j])//d
        d=A[k][k]
    return sg*A[n-1][n-1]
def valid(n,C):
    O=set()
    for w in permutations(range(n)):
        O.add(tuple(min([i]+[j for j in range(i+1,n) if C[j-i-1]],key=lambda p:w[p]) for i in range(n-1)))
    return sorted(O)
def mat(f):
    b=f_to_b(f)
    n=len(b)
    R=rows(b)
    return [[tuple(x-y for x,y in zip(R[i+n][3],R[j][3])) for j in range(n)] for i in range(n-1)]
def vd(f,O):
    n=len(f)
    a=mat(f)
    for p in O:
        m=[list(a[i][j]) for i,j in enumerate(p)]
        d=det(m)
        if abs(d)>1:
            return p,d
def test(n,B=2):
    S={}
    for b in product(range(-B,B+1),repeat=n-2):
        for m in (-1,1):
            f=(m,-1)+b
            C=tuple(mu(f_to_b(f)))
            if C not in S:S[C]=[valid(n,C),[]]
            if not vd(f,S[C][0]):
                S[C][1].append((f,equal(f_to_b(f),bases(tuple(x%2 for x in f_to_b(f))))))
    for C,(O,L) in S.items():
        if L:print(''.join(map(str,C)),len(O),len(L),L[:20])
if __name__=='__main__':
    for n in range(3,6):test(n,2)
