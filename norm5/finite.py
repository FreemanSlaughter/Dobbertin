"""Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Run with 'make' to regenerate the optional quintic witnesses.
With no argument, check all cases a=1..15, using the saved witnesses.
"""
from math import gcd
import random
import sys

class Field:
    """F_s realized by a primitive polynomial in the binary variable."""
    def __init__(self, a):
        self.a = a
        s = self.s = 1 << a
        for f in range(s+1, 2*s, 2):
            P, L = [], [None]*s
            x = 1
            while L[x] is None:
                L[x] = len(P)
                P.append(x)
                x <<= 1
                if x >= s:
                    x ^= f
            if len(P) == s-1:
                assert x == 1
                self.f, self.L, self.P = f, L, P+P
                return
        raise AssertionError

    def mul(self,x,y):
        return self.P[self.L[x]+self.L[y]] if x and y else 0

    def power(self,x,r):
        return self.P[(self.L[x]*r) % (self.s-1)] if x else 0

    def subfield_collision(self,d):
        # Compare D_d(x) once per input pair {x,x+1}.
        seen = set()
        for x in range(0,self.s,2):
            y = self.power(x,d)^self.power(x+1,d)
            if y in seen:
                return True
            seen.add(y)
        return False

    def prod(self,X,Y,f=None):
        # Polynomials in T in ascending order. If f is supplied, reduce
        # modulo T^5 + f[4] T^4 + ... + f[0] and pad to 5 coefficients.
        Z = [0]*(len(X)+len(Y)-1)
        for i,x in enumerate(X):
            if x:
                for j,y in enumerate(Y):
                    Z[i+j] ^= self.mul(x,y)
        if f is None:
            return Z
        for i in range(len(Z)-1,4,-1):
            for j,y in enumerate(f):
                Z[i-5+j] ^= self.mul(Z[i],y)
        return (Z+[0]*5)[:5]

    def quintic(self,f):
        # T^(s^5)=T mod F implies squarefree, all degrees 1 or 5.
        # T^s != T then excludes complete splitting.
        T = [0,1,0,0,0]
        X = T
        for i in range(5):
            for _ in range(self.a):
                X = self.prod(X,X,f)
            if i==0 and X==T:
                return False
        return X == T

    def inputs(self,theta):
        # d_ij(T,1) = theta[j] v_i(T,1) + theta[i] v_j(T,1).
        v = ([0,1], [1,0], [1,1], [0,0])
        return {(i,j):[self.mul(theta[j],x)^self.mul(theta[i],y)
                       for x,y in zip(v[i],v[j])]
                for i in range(4) for j in range(i+1,4)}

    def verify(self,A,theta,f):
        assert len(theta)==4 and len(f)==5
        assert all(0 <= x < self.s for x in theta+f)
        assert self.quintic(f)
        linear = self.inputs(theta)
        d = A*((self.s**5-1)//(self.s-1))-2
        assert d > 0
        X, Y = [], []
        for i in range(4):
            z = [1]
            for pair,L in linear.items():
                if i in pair:
                    z = self.prod(z,L)
            assert any(z)
            X.append(z)
            w = [1]
            for bit in bin(d)[2:]:
                w = self.prod(w,w,f)
                if bit=='1':
                    w = self.prod(w,z,f)
            Y.append(w)
        assert len(set(map(tuple,X)))==4
        for Z in (X,Y):
            for b,c,d,e in zip(*Z):
                assert b^c^d^e==0

    def find(self,A):
        """Search the linear net of quintics described in the paper."""
        rng = random.Random(100000*self.a+A)
        mul, power = self.mul, self.power
        pre = {}
        for x in range(1,self.s):
            pre.setdefault(power(x,A),[]).append(power(x,4))
        image = sorted(pre)
        if len(image)<4:
            return None
        for _ in range(500):
            x,y,z = rng.sample(image,3)
            if x^y^z not in pre:
                continue
            theta = [x,y,z,x^y^z]
            alpha = [rng.choice(pre[u]) for u in theta]
            h = [mul(power(r,self.s//2),power(u,-2))
                 for r,u in zip(alpha,theta)]
            linear = self.inputs(theta)
            basis = []
            for j in (1,2,3):
                k,l = sorted({1,2,3}-{j})
                # ell vanishes at h_k h_l r_0j + h_0 h_j r_kl
                b,c = mul(h[k],h[l]), mul(h[0],h[j])
                ell = [mul(b,u)^mul(c,v) for u,v in
                       zip(linear[0,j],linear[k,l])]
                for p,L in linear.items():
                    if p not in ((0,j),(k,l)):
                        ell = self.prod(ell,L)
                basis.append(ell)
            for i in range(16):
                b,c = rng.randrange(1,self.s),rng.randrange(1,self.s)
                t = [u^mul(b,v)^mul(c,w) for u,v,w in zip(*basis)]
                if t[-1]:
                    f = [mul(u,power(t[-1],-1)) for u in t[:5]]
                    if self.quintic(f):
                        self.verify(A,theta,f)
                        return theta+f
        return None

def standard(a,A):
    s = 1 << a
    return A==1 or (a%2 and (A==0 or (3*A-2)%(s-1)==0))

def main():
    if not __debug__:
        raise RuntimeError("Run Python with assertions enabled")
    generate = sys.argv[1:]==['make']
    assert generate or len(sys.argv)==1
    if not generate:
        with open('witnesses.txt') as stream:
            witnesses = iter(stream.readlines())
    print("a modulus standard subfield norm_bound quintic")
    for a in range(1,16):
        K = Field(a)
        s = K.s
        counts = [0]*4
        for A in range(s-1):
            h = (s-1)//gcd(A,s-1)
            if standard(a,A):
                row = 0
            elif K.subfield_collision(5*A-2):
                row = 1
            elif h>1 and s**5>(3+6*h*h*(h-1))**2:
                row = 2
            else:
                row = 3
                if generate:
                    W = K.find(A)
                    if W is None:
                        print('FAIL',a,A,h,file=sys.stderr)
                    else:
                        print(a,A,*W,file=sys.stderr)
                else:
                    b,B,*W = map(int,next(witnesses).split())
                    assert (a,A)==(b,B)
                    K.verify(A,W[:4],W[4:])
            counts[row] += 1
        assert sum(counts)==s-1
        print(a,K.f,*counts,flush=True)
    if not generate:
        assert next(witnesses,None) is None

if __name__=='__main__':
    main()
