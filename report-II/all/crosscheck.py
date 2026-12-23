"""Independently replay the first lift via powers in a quadratic quotient."""
from verify import check, standard, rotate
from pathlib import Path
from fields import irreducible

m=9
q=1<<m
M,N=q-1,q+1
p,c=3,2
check(irreducible(p,m),'base polynomial')
def field_product(a,b):
    u=0
    while b:
        if b&1:
            u ^= a
        b >>= 1
        a <<= 1
        if a>=q:
            a ^= q+p
    return u

table=[[field_product(a,b) for b in range(q)] for a in range(q)]
def mul(x,y):
    # (x0+x1*g)(y0+y1*g), with g^2=c*g+1
    a,b=x
    u,v=y
    w=table[b][v]
    return (table[a][u]^w,table[b][u]^table[a][v]^table[c][w])

def power(x,n):
    y=(1,0)
    while n:
        if n&1:
            y=mul(y,x)
        x=mul(x,x)
        n>>=1
    return y

g=(0,1)
check(power(g,N)==(1,0) and all(power(g,j)!=(1,0) for j in range(1,N)),'order')
xs=[]
for j in range(1,257,2):
    u,v=power(g,j)
    inv=power((table[c][v],0),q-2)
    z=mul((u,v),inv)
    check(power(z,q)==(z[0]^1,z[1]),'relative trace')
    xs.append(z)
rows=Path('l9.log').read_text().splitlines()[1:]
for e,row in zip(sorted(standard(m)),rows,strict=True):
    image={power((x,0),e)[0]^power((x^1,0),e)[0] for x in range(0,q,2)}
    kept=[]
    for t in range(0,q//2+1,3):
        d=e+((e-t)*pow(2,-1,N)%N)*M
        for x in xs:
            z=power(x,d)
            w=power((x[0]^1,x[1]),d)
            check(z[1]==w[1],'extension pair')
            if z[0]^w[0] in image:
                break
        else:
            kept.append(rotate(d,2*m))
    check(kept==[int(v.rstrip('?')) for v in row.split()[2:]],e,kept)
print('Direct extension arithmetic agrees on all lifts for m = 9.')
