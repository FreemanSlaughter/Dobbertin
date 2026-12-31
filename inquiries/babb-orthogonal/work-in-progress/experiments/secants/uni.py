from minors import *
from itertools import *
def one(n,f,C):
   out=[]
   for i in range(1,n):
      for P in combinations(range(n-1),i):
          p=tuple(j+(j in P) for j in range(n-1))
          if any(C[h] and all(t in P for t in range(j,j+h+1)) for j in range(n-1) for h in range(1,n-1-j)):
              continue
          out.append(p)
   return not vd(f,out)
if __name__=='__main__':
  for n in range(4,10):
    for t in range(3,n):
      L=[]
      for g in product((-1,0,1),repeat=n-t-1):
        for x,m in product((-1,1),repeat=2):
          f=(m,-1)+(0,)*(t-2)+(x,)+g
          C=mu(f_to_b(f))
          if one(n,f,C):L.append(f)
      if L:print('n,t',n,t,len(L),L[:6])
