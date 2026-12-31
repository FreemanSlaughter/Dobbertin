from itertools import product
from math import comb
A=[(0,0,0,1),(0,0,0,2)]
B=[(1,0,1,0),(1,0,0,1),(0,0,1,1),(0,0,0,2)]
H=set(x+y for x in A for y in B)^set(y+x for x in A for y in B)
def cap(one):
 p=[max(v[i] for v in one) for i in range(4)]
 return [sum(p)+sum(p[i+1:]) for i in range(4)]
hi=cap([v[:4] for v in H]); sv=cap([tuple(v[i]+v[i+4] for i in range(4)) for v in H]); print(hi,sv)
def step(x,v):
 z=[a+b for a,b in zip(x,v)]
 if z[0]%2==0 and z[4]%2==0:
  return z[1],z[2],z[3],z[0]//2,z[5],z[6],z[7],z[4]//2
def explore(start):
 seen=set(start);q=list(seen)
 for v in q:
  for s in H:
   u=step(v,s)
   if u and u not in seen: seen.add(u);q.append(u)
 return seen
if __name__=='__main__':
 print([len(explore([s])) for s in [(1,)*8, (1,2,2,1,2,2,2,1), (0,0,0,0,0,0,0,0)]])
def rot(s):return (2*s[3],s[0],s[1],s[2],2*s[7],s[4],s[5],s[6])
def poly(s):return set(map(rot,s))
def bounds():
 ls=[H,poly(H),poly(poly(H)),poly(poly(poly(H)))]
 def f(w):
  return sum(max(sum(a*b for a,b in zip(w,z)) for z in g) for g in ls)
 return f
def states():
 b=bounds()
 def xy(x):
  return all(0<=x[i]<=hi[i%4] for i in range(4))
 test=[]
 for m in product(range(-1,2),repeat=4):
  p=b((*m,0,0,0,0))
  if p<sum(hi[i]*max(0,a) for i,a in enumerate(m)):
    test.append((m,p))
 xx=[x for x in product(*[range(i+1) for i in hi]) if all(sum(a*b for a,b in zip(x,m))<=p for m,p in test)]
 print('x',len(xx),len(test),flush=True)
 tests=[]
 for m in product(range(-1,2),repeat=4):
  p=b(m+m)
  if p<sum(2*hi[i]*max(0,a) for i,a in enumerate(m)):
   tests.append((m,p))
 ss={x for x in product(*[range(i+1) for i in sv]) if all(sum(a*b for a,b in zip(x,m))<=p for m,p in tests)}
 print('s',len(ss),len(tests),flush=True)
 S={x+y for x in xx for y in xx if tuple(a+b for a,b in zip(x,y)) in ss}
 print('xy',len(S),flush=True)
 for it in range(20):
  m=len(S)
  if it%2==0:S={u for v in S for s in H if (u:=step(v,s)) in S}
  else:S={v for v in S if any(step(v,s) in S for s in H)}
  print(it,len(S),flush=True)
 return S
if __name__=='__main__': S=states()
