from collections import defaultdict
from itertools import product
def search(m,n):
  E={0,1,2,4,8}
  if n%2==0:E.update((5,10))
  g=defaultdict(list)
  for a,b in product(range(15),repeat=2):
    if (b-a)%5 and (b-m*a)%15 in E:
      for c in range(15):
        if (c-b)%5 and (c-m*a)%15 in E:g[a,b].append((b,c))
  for s in tuple(g):
    X={s}
    for _ in range(n):X={j for i in X for j in g[i]}
    if tuple(2*t%15 for t in s) in X:return True
  return False
for m in range(15):print(m,[n for n in range(3,30) if not search(m,n)])
