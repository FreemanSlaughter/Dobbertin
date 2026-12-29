"""Independent rational examples for the order-four table.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from fractions import Fraction as F
from itertools import product
from collections import Counter

def times(X,Y,m):
    ans=[F(0)]*4
    for i,x in enumerate(X):
        for j,y in enumerate(Y):
            ans[(i+j)%4]+=x*y*(m if i+j>=4 else 1)
    return ans
def inverse(X,m):
    a,b,c,d=X
    V=[a,-b,c,-d]
    e,f,g,h=times(X,V,m)
    assert f==h==0
    q=e*e-m*g*g
    return times(V,[e/q,0,-g/q,0],m)
def weight(x):
    if not x: return 2**100
    x=F(x)
    return F(x.numerator&-x.numerator,x.denominator&-x.denominator)
def check(Y,u):
    m=2**u
    if not any(Y):return
    a,b,c,d=inverse(Y,m)
    A,B,C=weight(b),weight(c),weight(d)
    if not (weight(a)>1 and A==1 and m*B**2>1 and m*C**2>1):return
    h=min(B,C,1)
    y0,y1,y2,y3=Y
    # Evaluate each path directly on characters, including missing denominators.
    def pair(i,x,y):
        return F(i*x),F(i*y)
    q=[pair(1,y1,y2),pair(1,y0,y1),pair(h,m*y3,y0),pair(h,m*y2,m*y3)]
    z=[q[0],(q[1][0]+1,q[1][1]),(q[2][0],q[2][1]+h),q[3]]
    terms=set()
    for path,cost in [([0,3],C),([0,1,3],B),([0,2,3],B),([0,1,2,3],1)]:
        if cost!=h:continue
        edges=list(zip(path,path[1:]))+[(i,i) for i in (1,2) if i not in path]
        elem={(0,0)}
        for i,j in edges:
            elem^={(a0+z[i][0]-q[j][0],a1+z[i][1]-q[j][1]) for a0,a1 in elem}
        terms^=elem
    s,t,r,v=y1-y0,y2-y1,y0-m*y3,m*(y3-y2)
    forward=t==v==0
    failed=forward or not terms
    if h<1:
        expect=C==B**2 and (forward or (y1==m*C*y2 and y2==m*C*y3))
    else:
        if B==1: s,t,r,v,C=1-s,-t,-1-r,-v,2 if C==1 else 1
        if C>1:expect=(s==t==0 or (r==-1 and s==0))
        else:expect=(s,t,r,v) in [(1,t,-1,1),(1,0,-1,v),(0,1,0,v),(0,1,-1,1)]
    assert expect==failed,(u,Y,a,b,c,d,s,t,r,v,B,C)
    name=''.join(x for x,y in zip("DEF",[weight(d),weight(c),1]) if y==h)
    return name,failed
if __name__=='__main__':
    assert __debug__
    counts=Counter()
    for u in (1,3,5,7):
        m=2**u
        for a,b,c,d in product([-2,0,2],[1,-1,3],*[list(map(F,[-2,-1,F(-1,2),F(1,4),0,F(1,2),1,2]))]*2):
            result=check(inverse([F(a),F(b),c,d],m),u)
            if result:counts[result]+=1
        for r,s,t,v in product(range(-2,3),repeat=4):
            K=list(map(F,[r,s,t,F(v,m)]))
            result=check(times(K,[F(-1,m-1)]*4,m),u)
            if result:counts[result]+=1
        if u>=5:
            for a,b,c in product([1,3,5],[1,3],[-1,1]):
                for X,Z in [([F(a,2),F(b,4),0,0],[1,-1,0,0]),
                            ([F(a),F(b,2),0,0],[-m//4,1,0,0])]:
                    Y=times(X,inverse(list(map(F,Z)),m),m)
                    if c<0:Y=[-1-Y[0]]+[-x for x in Y[1:]]
                    result=check(Y,u)
                    if result:counts[result]+=1
    for name in sorted(set(a for a,b in counts)):
        print(name, counts[name,False]+counts[name,True], counts[name,True])
