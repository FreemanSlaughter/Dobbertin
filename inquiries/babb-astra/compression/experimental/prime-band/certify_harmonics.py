"""Integer phase-weight certificate with a pointwise Taylor majorant."""
from certify import *
ROOT = Path(__file__).resolve().parent
from math import comb
from functools import lru_cache

L=40
@lru_cache(None)
def weight(n,G,T):
 assert sum(abs(v) for v in n)<=4*G
 if n==(0,0):return [T]+[0]*4
 power={0:1};coef=Counter()
 for k in range(L+1):
  q,r=divmod(T,factorial(k)*(2*G)**k);assert r==0
  for m in range(5):coef[m]+=q*power.get(m,0)
  nxt=Counter()
  for deg,v in power.items():
   for j in (1,2):
    for sign in (1,-1):nxt[deg+sign*j]+=v*n[j-1]
  power=nxt
 coef[0]+=T//(1<<64)
 return [coef[m] for m in range(5)]

def kernel(table,axis,coeff):
 out=Counter()
 for k,v in table.items():
  for j in range(5):
   out[k[:axis]+(j,)+k[axis+1:]]+=v*coeff[abs(j-k[axis])]
 return out

def xtensor(r,D,ww):
 table={}
 for (a,b),t in TABLE.items():
  table[a,b]={k:c*r[0]**(a+b)*prod(r[j+1]**k[j] for j in range(3))*D**(16-a-b-sum(k)) for k,c in t.items()}
 result={}
 for ab,base in table.items():
  val=base
  for j,w in enumerate(ww):val=kernel(val,j,w)
  for cd,other in table.items():result[ab+cd]=sum(v*val.get(k,0) for k,v in other.items())
 return result

def verify(row):
 p,a,b,c,sign,e=row['key'];D=row['denominator'];R=row['radii'];J=row['chosen'];G=row['gamma_denominator'];N=row['gamma_numerators']
 assert len(R)==e and min(R)>0 and len(N)==e and all(len(x)==4 and all(len(y)==2 for y in x) for x in N)
 U=sorted([0,a*e*sign%p,b*e*sign%p,c*e*sign%p]);gaps=[U[i+1]-U[i] for i in range(3)]+[p-U[-1]];base=U[(gaps.index(max(gaps))+1)%4];U=sorted((u-base)%p for u in U)
 assert len(set(U))==4 and 4*U[-1]<p and gcd(e,p)==1
 assert len({u%e for u in U})==4
 if J:assert len({(u-v)%e for u in U for v in U})==13
 groups={j:[(j-u)%e for u in U] for j in J};central={i:j for j,rr in groups.items() for i in rr}
 assert len(central)==4*len(J) and J==sorted(set(J))
 for j in range(e):
  nums=[N[i][k] for i in range(e) for k,u in enumerate(U) if (i+u)%e==j]
  assert len(nums)==4 and all(sum(n[k] for n in nums)==0 for k in range(2))
  if j in J:assert nums==[[0,0]]*4
 # exp(3)<32 follows from exp(1)<3. Taylor remainder is bounded uniformly.
 assert 128*4**(L+1)*(1<<64)<factorial(L+1)
 T=factorial(L)*(2*G)**L
 assert T%(1<<64)==0
 matrices={};mult=1
 for i in range(e):
  slots=sorted(range(4),key=lambda k:(i+U[k])%e!=central.get(i,i))
  r=[R[(i+U[k])%e]*(1<<((i+U[k])//e)) for k in slots]
  ww=[weight(tuple(N[i][k]),G,T) for k in slots]
  mat=xtensor(r,D,ww[1:])
  if i in central:
   assert ww[0]==[T]+[0]*4
   matrices[i]=mat
  else:
   val=sum(v*ww[0][abs(a+b-c-d)] for (a,b,c,d),v in mat.items());assert val>0;mult*=val
 for j,rr in groups.items():
  private=[(i+u)%e for i in rr for u in U if (i+u)%e!=j]
  assert len(set(private))==12 and not set(private)&set(J)
  val=contract([matrices[i] for i in rr]);assert val>0;mult*=val
 rhs=(1<<(2*p))*D**(24*e)*T**(4*e-4*len(J))*prod(R)**8
 assert mult<rhs
 return (rhs//mult).bit_length()-1

if __name__=='__main__':
 import sys
 data=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else ROOT / 'harmonic-certificates1400.json').read_text())
 rows=[data] if isinstance(data,dict) else data
 for row in rows:print(row['key'],verify(row),flush=True)
 print('Verified',len(rows),'pointwise exponential-majorant bounds by exact integers.')
