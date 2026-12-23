"""Check numerical estimates and compare rank records for the targeted search."""
import csv
from fractions import Fraction as F
from math import prod, gcd
def read(f):
    with open(f) as table:
        return [tuple(map(int,r.values())) for r in csv.DictReader(table)]
def D(i):return prod(2**j-1 for j in range(1,i+1))
def E(j,m):return sum(F(2**(i*m),D(i)) for i in range(1,j+1))
def c(m):return sum(F((-1)**(i+1),2**i*D(i)) for i in range(1,m+1))
for A,a in [(25,90),(64,300)]:
    assert A**a < (A+1)**(a-1)
assert c(3)==F(71,168) and c(3)-c(5)==F(61,312480)
assert E(2,2)<10 and E(3,3)<54 and E(4,4)<505 and (54+E(5,5))*3000<2**25
assert F(54,4096)+F(1,256)+F(1,48)+F(1,21)+F(16,315)<F(1,7)
assert int(c(13)*10**14)==int(c(14)*10**14)==42242380982679
for d,coef,const in [(5,1226,1700),(9,1226,1700),(17,14962,18000)]:
    C=(d-1)//4
    N2=4*d*(d-1)
    N3=8*d*(d-1)*(d-2)
    assert (2+N2*(C+1))*3+2+N3*(C+1)<12*coef
    assert (1+N2*(C+2))*3+1+N3*(C+2)+12<12*const
    n=29 if d<17 else 37
    assert (2**n-12*const-1)**2>(12*coef+6)**2*2**n
def key(n,d):
    M=2**n-1
    values=[d]
    if gcd(d,M)==1:values.append(pow(d,-1,M))
    return min((x<<i)%M for i in range(n) for x in values)
rows=read('critical.csv')
miss=[2*m+1 for m,a,u,p,g in rows if not g]
tested=read('misses.csv')
assert [(n,d) for n,d,w in tested]==[(n,d) for n in (29,31) for d in miss]
assert open("misses.in").read()==''.join(f"{n} {d}\n" for n,d,w in tested)
u={d:r for _,d,r in read('search/units29.csv')}
for n,target in [(29,(169821710,547)),(31,(679035254,631))]:
    runs={key(n,2**j-1) for j in range(1,n)}
    ref={2**j-1:r for b,j,r in read("units/runs.csv") if b==n}
    nonrun=[]
    for b,d,w in tested:
        if b!=n:continue
        assert 0<=w<2**(n-1) and w%2==0 and w%n in [0,1,2]
        if n==29 and key(n,d) in u:assert u[key(n,d)]==w
        if key(n,d) in runs:assert ref[d]==w
        else:nonrun.append((w,d))
    assert len(nonrun)==19 and max(nonrun)==target
    print(n,'critical exceptions outside runs',len(nonrun),'top',max(nonrun))
print('Bounds and tables checked.')
