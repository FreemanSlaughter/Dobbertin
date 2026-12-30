"""Exploratory floating-point grid. These estimates are unproved."""
from math import *
def prime(p):return p>1 and all(p%q for q in range(2,isqrt(p)+1))
def angle(p):
 I=[]
 V=0
 for beta in range(1,p):
    pairs=[(a,(a*beta+p//2)%p-p//2) for a in range(1,p//2+1)]
    I.append(min((max(a,abs(b)),a+abs(b)) for a,b in pairs))
    V=max(V,min(max(a,b)-min(0,b) for a,b in pairs))
 return max(a for a,b in I)/p,max(b for a,b in I)/(2*p),V/p
def good(p,D,L,C,A,B,V):
 if 11*(D-1)+4*C*p/(L+1)>=C: return False
 if L*5>=p*C:return False
 if C<=max(72,8*(D-1)):return False
 for d,loss in [(D,0),(min(L,2*C/5),0),(max(D,2*C/5),5),(L,5)]:
    if loss and L<2*C/5:continue
    if d<loss+2:return False
    de=d/(2*C*p)
    b=(loss+1)/(2*d)+1/(2*(L+1))
    W=max(A,B+b,max(V,V/2+b,1/(2*p)+b+1/(2*d))+de)
    if 151/16*de+4*W>=1:return False
 return True
def best(p):
 A,B,V=angle(p)
 best=(99999,0,0)
 for D in range(5,min(p,14)):
    for L in range(4*p+1,14*p,5):
        x,y=0,best[0]
        if not good(p,D,L,y-1,A,B,V):continue
        while y-x>1:
          z=(x+y)//2
          if good(p,D,L,z,A,B,V):y=z
          else:x=z
        best=(y,D,L)
 return best
if __name__=='__main__':
 for p in range(17,127):
    if prime(p):
        C,D,L=best(p);print(p,C,D,L,C*p,C*p*p)
