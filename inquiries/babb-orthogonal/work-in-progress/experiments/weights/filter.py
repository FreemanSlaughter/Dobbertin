from itertools import product, combinations_with_replacement
from collections import defaultdict,Counter
from extemp import check
def alphabet(name=4):
    zero,one=check(name)
    raw=[(i,j,x,1-y) for i,j,x,y in zero+one if i!=j]
    src={i for i,_,_,_ in raw}
    code={i:a for a,i in enumerate(sorted(src))}
    return [(code[i],code[j],a,b) for i,j,a,b in raw]

def allmoves(name=4):
    arcs=alphabet(name)
    xs=range(8)
    carry=[(0,)*8]
    for i in xs:
        carry.append(tuple(int(i==j) for j in xs))
        for k in range(i,8):carry.append(tuple(int(i==j)+int(k==j) for j in xs))
    bybit=defaultdict(list)
    for c in carry:
        bybit[c[0],c[4]].append((sum(c),c))
    print('arcs',len(arcs))
    def gen():
        for ((i,j,x,y),(k,l,r,s),(m,n,a,b)) in product(arcs,repeat=3):
            for (p,q),items in bybit.items():
                u=(x+r+a+p)%2^1
                v=(y+s+b+q)%2^1
                z=(x+r+a+p)//2
                w=(y+s+b+q)//2
                if z+w>2:continue
                for co,c in items:
                    if co+z+w<=2:yield (i,k,m,c),(j,l,n,c[1:4]+(z,)+c[5:]+(w,)),u+2*v,z+w
    edges=list(gen())
    print('edges',len(edges))
    return edges
def prune(edges):
    while True:
        a={i for i,*_ in edges};b={j for i,j,*_ in edges}
        V=a&b
        print('prune',len(edges),len(V),flush=True)
        if V==a==b:return edges
        edges=[e for e in edges if e[0] in V and e[1] in V]
if __name__=='__main__':
    E=prune(allmoves())
    print('retained', len(E))
