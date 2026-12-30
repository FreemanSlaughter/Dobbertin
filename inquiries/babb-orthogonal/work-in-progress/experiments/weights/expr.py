from math import gcd
from collections import Counter,defaultdict
from itertools import combinations
w=int.bit_count
def low(x,n):
 M=2**n-1
 return min(x*2**i % M for i in range(n))
def dig(n,d):
 k=n//2;M=2**n-1
 Ps=[w(i)+w(-i*d % M) for i in range(1,M)]
 if min(Ps)!=k or Ps.count(k)!=n:return
 j=Ps.index(k)+1;e=(-d*j)%M
 if gcd(e,M)>1:return
 Vs=[(w(i)+w(-i*e%M)+w(-i*j%M)-k,w(i))for i in range(1,M)]
 return n,d,j,e,w(j),w(e),min(Vs),[(a,b) for a,b in Counter(Vs).items() if a[0]<=5]
def test():
 for n in range(5,18,2):
  M=2**n-1
  for d in range(1,M):
   if w(d)>n//2+2 or gcd(d,M)>1 or d>low(d,n) or d>low(pow(d,-1,M),n):continue
   if any(w(d*j%M)>n//2+1+w(j) for j in range(1,M,2) if w(j)<=4):continue
   r=dig(n,d)
   if r:print(r,flush=True)
if __name__=='__main__':test()
