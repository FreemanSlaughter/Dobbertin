"""Direct finite-field checks for the Dobbertin image and inverse.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The forward evaluation uses only the defining exponent in a quadratic
algebra. It compares with the quintic formula for each field element.
"""


def check(a,tail):
    s=1<<a
    q=s**5
    e=(q-1)//(s-1)-2
    big=(q*q-1)//(s*s-1)-2
    table=[]
    log=[None]*q
    x=1
    for i in range(q-1):
        assert 0<x<q and log[x] is None
        log[x]=i
        table.append(x)
        x=x<<1
        if x>=q:
            x^=q+tail
    assert x==1

    def power(x,k):
        assert x or k>0
        return table[(log[x]*k)%(q-1)] if x else 0

    def mul(x,y):
        return table[(log[x]+log[y])%(q-1)] if x and y else 0

    def sq(x):
        return mul(x,x)

    def trace(x,n):
        t=0
        for _ in range(n):
            t^=x
            x=sq(x)
        assert t in (0,1)
        return t

    def forward(t):
        # The coefficient of X in X^big modulo X^2+X+t.
        r,v=1,0
        for bit in bin(big)[2:]:
            r,v=sq(r)^mul(t,sq(v)),sq(v)
            if bit=='1':
                r,v=mul(t,v),r^v
        return v

    def coefficients(z):
        vector=[1,0,0,0,0,0]
        for _ in range(5):
            for j in range(5,0,-1):
                vector[j]^=mul(z,vector[j-1])
            z=power(z,s)
        return vector[1:]

    derivative={power(x,e)^power(x^1,e) for x in range(0,q,2)}
    assert len(derivative)==q//2
    inverse=[None]*q
    for t in range(q):
        y=forward(t)
        assert inverse[y] is None
        inverse[y]=t
        assert (y in derivative)==(trace(t,5*a)==0)

    xzero=uzero=inside=singular=0
    for z in range(q):
        truth=z in derivative
        if power(z,s)==z:
            assert inverse[sq(z)]==sq(z)^1
            assert truth==(trace(z^1,a)==0)
        if z==1:
            assert truth
            continue
        X,Y,Z,R,S=coefficients(z)
        XS=mul(X,S)
        L=1^Y^mul(X,Z)^sq(Z)
        C=1^Y^mul(X,Z)^mul(sq(X),R^XS)
        D=1^mul(sq(X),C)
        assert D
        T=mul(R^XS^sq(XS)^mul(L,C),power(D,-1))
        assert truth==(trace(T,a)==0)
        c=power(C,s//2)
        u=mul(c^Z^mul(X,XS),power(1^mul(X,c),-1))
        Xu=mul(X,u)
        V=mul(S,1^Xu)^mul(c,sq(u))
        assert T==R^XS^sq(XS)^mul(C,sq(u))
        assert truth==(trace(R^mul(c,u),a)==0)
        xzero+=X==0
        uzero+=u==0
        inside+=(u==0 and truth)
        singular+=Xu==1
        if power(z,s)==z:
            continue
        A=mul(X,V^u)^mul(u,Z^u)
        B=mul(V,Z^u)^sq(u)^mul(Xu,T)
        P=[mul(A,sq(T))^mul(B^sq(u),T)^sq(V),
           sq(T)^mul(A,T)^B^sq(u),B,1^A,A,1]
        Q=[mul(z,T)^V,z^u,z]
        for i in range(5,1,-1):
            t=mul(P[i],power(z,-1))
            for j in range(3):
                P[i-2+j]^=mul(t,Q[j])
            assert P[i]==0
        assert P[1]
        root=mul(P[0],power(P[1],-1))
        assert Q[0]^mul(Q[1],root)^mul(z,sq(root))==0
        assert inverse[sq(z)]==sq(root)^root^T
    assert 2*inside==(q-1)//(s-1)-1
    assert 2*(uzero-inside)==(q+1)//(s+1)-1
    print('a',a,'field size',q,'image size',len(derivative),
          'X=0',xzero,'u=0',uzero,'Xu=1',singular)


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    for a,tail in ((1,5),(2,9),(3,3)):
        check(a,tail)
