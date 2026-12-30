"""Use third norms when two slots have merged, with rational radii."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
from itertools import product
from math import factorial,prod,gcd
from collections import Counter

def verify(row):
 p,a,b,c,sign,e=row['key'];D=row['denominator'];R=row['radii'];k=row['k']
 U=sorted([0,a*e*sign%p,b*e*sign%p,c*e*sign%p]);gaps=[U[i+1]-U[i] for i in range(3)]+[p-U[-1]];base=U[(gaps.index(max(gaps))+1)%4];U=sorted((u-base)%p for u in U)
 assert len(set(U))==4 and 4*U[-1]<p and gcd(e,p)==1
 assert gcd(e,gcd(gcd(U[1],U[2]),U[3]))==1
 assert min(R)>0 and len(R)==e
 slots=sorted(set(u%e for u in U));assert len(slots)==k
 words={x:factorial(sum(x))//prod(factorial(j) for j in x) for x in product(range(3),repeat=k) if sum(x)}
 square=Counter()
 for x,v in words.items():
  for y,t in words.items():square[tuple(a+b for a,b in zip(x,y))]+=v*t
 m2=m4=1
 for i in range(e):
  widths=[sum(1<<((i+u)//e) for u in U if u%e==r) for r in slots]
  r=[R[(i+u)%e]*v for u,v in zip(slots,widths)]
  if k<=3:m2*=sum(v*v*prod(r[j]**(2*x[j]) for j in range(k))*D**(4*k-2*sum(x)) for x,v in words.items())
  if k>=3:m4*=sum(v*v*prod(r[j]**(2*x[j]) for j in range(k))*D**(8*k-2*sum(x)) for x,v in square.items())
 if k==2:lhs=m2;rhs=(1<<p)*D**((4*k-4)*e)*prod(R)**4
 elif k==3:lhs=m2*m4;rhs=(1<<(3*p))*D**((12*k-12)*e)*prod(R)**12
 elif k==4:lhs=m4;rhs=(1<<(2*p))*D**((8*k-8)*e)*prod(R)**8
 else:raise AssertionError(k)
 assert lhs<rhs
 return (rhs//lhs).bit_length()-1
if __name__=='__main__':
 if not __debug__:raise SystemExit('Enable assertions')
 rows=json.loads((ROOT / 'merged1400.json').read_text())
 for row in rows:print(row['key'],verify(row),flush=True)
 print('Verified',len(rows),'merged-support bounds with the actual number of phases.')
