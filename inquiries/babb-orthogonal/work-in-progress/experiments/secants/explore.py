from itertools import combinations,product
from collections import Counter,defaultdict

def rank(bits):
    piv={}
    for b in bits:
        while b:
            h=b&-b
            if h not in piv:
                piv[h]=b
                break
            b^=piv[h]
        if not b:return 0
    return len(piv)

def rows(b):
    n=len(b)
    l=[(i,0) for i in range(n)] +[(i,1) for i in range(n-1)]
    rows=[]
    for i,a in l:
        c=[(b[(j-i)%n]*(1+(j<i))+int(j==i+1)*a) for j in range(1,n)]
        rows.append((i,a,sum((x%2)<<j for j,x in enumerate(c)),tuple(c)))
    return rows

def bases(bits):
    r=len(bits)-1
    l=rows(bits)
    N=len(l)
    out=[]
    for k in range(N):
        terms=[]
        for I in combinations([j for j in range(N) if j!=k],r):
            if not rank(l[i][2] for i in I) or not rank(l[i][2] for i in range(N) if i not in I and i!=k):continue
            terms.append(I)
        out.append(terms)
    return out

def equal(b,terms):
    l=rows(b)
    for parts in terms:
        if len(parts)==0:continue
        S=set()
        for I in parts:
            exp=tuple(map(sum,zip(*(l[i][3] for i in I))))
            if exp in S:S.remove(exp)
            else:S.add(exp)
        if S:return False
    return True

def search(n,B=3):
    for c in product(range(2),repeat=n-2):
        bits=(1,0)+c
        terms=bases(bits)
        S=[]
        for b in product(*(range(-B+(B+x)%2,B+1,2) for x in bits)):
            if not -2<=b[1]-b[0]<=0:continue
            if equal(b,terms):
                S.append(b)
        print(n,''.join(map(str,bits)),list(map(len,terms)),len(S),S[:16])

if __name__=='__main__':
    for n in range(2,7):search(n,3)
