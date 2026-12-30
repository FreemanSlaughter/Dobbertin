"""Integer verification of the selected-column fourth-moment bound."""
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
from collections import Counter
from itertools import product
from math import factorial,prod,gcd

if not __debug__:raise SystemExit('Enable assertions.')
P={x:factorial(sum(x))//prod(factorial(a) for a in x) for x in product(range(3),repeat=4) if sum(x)}
PAIR={}
for x,a in P.items():
 for y,b in P.items():
  k=tuple(u+v for u,v in zip(x,y))
  PAIR[k]=PAIR.get(k,0)+a*b
TABLE={}
for x,a in P.items():
 for y,b in P.items():
  key=x[0],y[0];t=TABLE.setdefault(key,Counter())
  t[tuple(u+v for u,v in zip(x[1:],y[1:]))]+=a*b
K=list(product(range(3),repeat=4))
TRANS={key:[(x,tuple(i+j for i,j in zip(key,x))) for x in K if all(i+j<=2 for i,j in zip(key,x))] for key in K}

def tensor(r,D):
 table={}
 for (a,b),t in TABLE.items():
  table[a,b]={k:c*r[0]**(a+b)*prod(r[j+1]**k[j] for j in range(3))*D**(16-a-b-sum(k)) for k,c in t.items()}
 return {(a,b,c,d):sum(v*table[c,d].get(k,0) for k,v in table[a,b].items()) for a,b,c,d in K}

def contract(mats):
 acc={(0,0,0,0):1}
 for mat in mats:
  nxt=Counter()
  for key,v in acc.items():
   for k,dst in TRANS[key]:nxt[dst]+=v*mat[k]
  acc=nxt
 return acc[(2,2,2,2)]

def verify(row):
 p,a,b,c,sign,e=row['key'];D=row['denominator'];R=row['radii'];J=row['chosen']
 assert 1<e<p and gcd(e,p)==1 and len(R)==e and min(R)>0 and sign in (1,-1)
 U=sorted([0,e*sign*a%p,e*sign*b%p,e*sign*c%p])
 gaps=[U[i+1]-U[i] for i in range(3)]+[p-U[-1]]
 k=gaps.index(max(gaps));base=U[(k+1)%4]
 U=sorted((u-base)%p for u in U)
 assert len(set(U))==4 and 4*U[-1]<p and gcd(e,gcd(gcd(U[1],U[2]),U[3]))==1
 assert J==sorted(set(J)) and all(0<=j<e for j in J)
 if J:assert len({(u-v)%e for u in U for v in U})==13
 groups={j:[(j-u)%e for u in U] for j in J};central={i:j for j,rr in groups.items() for i in rr}
 assert len(central)==4*len(J)
 mult=1;matrices={}
 for i in range(e):
  slots=sorted(U,key=lambda u:(i+u)%e!=central.get(i,i))
  r=[R[(i+u)%e]*(1<<((i+u)//e)) for u in slots]
  if i in central:matrices[i]=tensor(r,D)
  else:
   val=sum(v*v*prod(r[j]**(2*k[j]) for j in range(4))*D**(32-2*sum(k)) for k,v in PAIR.items())
   assert val>0;mult*=val
 for j,rr in groups.items():
  private=[(i+u)%e for i in rr for u in U if (i+u)%e!=j]
  assert len(set(private))==12 and not set(private)&set(J)
  val=contract([matrices[i] for i in rr]);assert val>0;mult*=val
 rhs=(1<<(2*p))*D**(24*e)*prod(R)**8
 assert mult<rhs,(p,a,b,c,sign,e)
 return (rhs//mult).bit_length()-1

if __name__=='__main__':
 import sys
 rows=json.loads((Path(sys.argv[1]) if len(sys.argv)>1 else ROOT / 'certificates1400.json').read_text())
 for row in rows:print(row['key'],verify(row),flush=True)
 print('Verified',len(rows),'strict fourth-moment inequalities.')
