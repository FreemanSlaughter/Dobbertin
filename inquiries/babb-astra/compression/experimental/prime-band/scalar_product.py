"""Exact product of fourth norms along a geometric sequence of radii."""
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parent
from itertools import product
from math import factorial,prod,gcd
from functools import cache

B=1<<48
D=1<<96
@cache
def theta_table(e):
 target=2*B**e;lo,hi=B,2*B
 while lo+1<hi:
  mid=(lo+hi)//2
  if mid**e>=target:hi=mid
  else:lo=mid
 assert hi**e>=target
 r=[B]
 for j in range(1,e):r.append((r[-1]*hi+B-1)//B)
 return r

@cache
def terms(k):
 ww={x:factorial(sum(x))//prod(factorial(j) for j in x) for x in product(range(3),repeat=k) if sum(x)}
 vv={}
 for x,a in ww.items():
  for y,b in ww.items():
   z=tuple(i+j for i,j in zip(x,y));vv[z]=vv.get(z,0)+a*b
 return vv

def verify(row):
 p,a,b,c,sign,e,N,D=map(int,row)
 assert p>e>0 and N>0 and sign in (-1,1) and gcd(e,p)==1
 U=sorted([0,a*e*sign%p,b*e*sign%p,c*e*sign%p]);gaps=[U[i+1]-U[i] for i in range(3)]+[p-U[-1]];base=U[(gaps.index(max(gaps))+1)%4];U=sorted((u-base)%p for u in U)
 assert len(set(U))==4 and U[-1]*4<p and gcd(e,gcd(gcd(U[1],U[2]),U[3]))==1
 r=theta_table(e)
 def upper(u):q,j=divmod(u,e);return r[j]<<q
 groups={}
 for u in U:groups[u%e]=groups.get(u%e,0)+upper(u)
 w=[N*v for k,v in sorted(groups.items())];k=len(w);K=B*D
 degree=8*k
 coef={}
 for nu,v in terms(k).items():
  m=sum(nu);coef[m]=coef.get(m,0)+v*v*prod(z**(2*n) for z,n in zip(w,nu))
 coef={m:v*K**(degree-2*m) for m,v in coef.items()}
 result=1;exponent=0
 for i in range(e):
  value=sum(v*upper(2*i*m) for m,v in coef.items())
  two=(value&-value).bit_length()-1
  result*=value>>two;exponent+=two
 assert D&(D-1)==0
 shift=2*p+4*(e-1)+48*(degree+1)*e+(D.bit_length()-1)*(degree-8)*e-exponent
 rhs=N**(8*e)
 if shift>=0:rhs<<=shift
 else:result<<=-shift
 assert result<rhs,(p,a,b,c,sign,e)
 return (rhs//result).bit_length()-1

if __name__=='__main__':
 import sys
 if not __debug__:raise SystemExit('Enable assertions')
 rows=list(csv.reader((Path(sys.argv[1]) if len(sys.argv)>1 else ROOT / 'scalar1447.csv').open()))
 assert rows.pop(0)==['p','a','b','c','sign','e','q_numerator','q_denominator']
 for i,row in enumerate(rows):
  verify(row)
  if i%100==99:print('Verified',i+1,flush=True)
 print('Verified',len(rows),'scalar product comparisons.')
