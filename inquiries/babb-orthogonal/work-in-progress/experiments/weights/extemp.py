from collections import Counter,defaultdict
from itertools import product
def graph(name):
    if name == 1:
        states = list(range(-3, 14))
        edges = [(c, (13*x - 3*y + c)//2, x, y)
                 for c in states for x, y in product(range(2), repeat=2)
                 if not (x - y + c) % 2]
        return states, edges
    delay = name
    carries = range(-1, 3)
    states = list(product(product(range(2), repeat=3),
                          product(carries, repeat=delay)))
    index = {v: i for i, v in enumerate(states)}
    edges = []
    for i, (xs, cs) in enumerate(states):
        for x, c in product(range(2), carries):
            if name == 2:
                y = xs[0] + xs[2] - x + c - 2*cs[0]
            else:
                y = x + xs[1] - xs[0] + cs[0] - 2*c
            if y in (0, 1):
                j = index[(xs[1:] + (x,), cs[1:] + (c,))]
                edges.append((i, j, x, y))
    return list(range(len(states))), edges


def scc(states, edges):
    adj, rev = defaultdict(list), defaultdict(list)
    for i,j,x,y in edges:
        adj[i].append(j)
        rev[j].append(i)
    order, seen = [], set()
    for v in states:
        stack = [(v, False)]
        while stack:
            u, finished = stack.pop()
            if finished:
                order.append(u)
            elif u not in seen:
                seen.add(u)
                stack.append((u, True))
                stack.extend((j, False) for j in adj[u])
    seen = set()
    for v in order[::-1]:
        if v in seen:
            continue
        part, todo = {v: 0}, [v]
        seen.add(v)
        odd = False
        for u in todo:
            for j in rev[u]:
                if j not in seen:
                    part[j] = 1 - part[u]
                    todo.append(j)
                    seen.add(j)
                elif j in part and part[j] == part[u]:
                    odd = True
        if odd:
            yield part


def check(name):
    states, edges = graph(name)
    for part in scc(states, edges):
        inside = [(i,j,x,y) for i,j,x,y in edges if i in part and j in part]
        if len({x for i,j,x,y in inside}) < 2 or len({y for i,j,x,y in inside}) < 2:
            continue
        h = dict.fromkeys(part, 0)
        for _ in part:
            improved = False
            for i,j,x,y in inside:
                t = h[i]+1+2*(x-y)
                if t<h[j]:
                    h[j] = t
                    improved = True
            if not improved: break
        ok = all(1+2*(x-y)+h[i]-h[j]>=0 for i,j,x,y in inside)
        red=[(i,j,x,y,1+2*(x-y)+h[i]-h[j]) for i,j,x,y in inside]
        assert ok
        # Keep only edges on some directed cycle of cost one.
        a=defaultdict(set);b=defaultdict(set)
        for i,j,x,y,c in red:
            if c==0:a[i].add(j);b[j].add(i)
        def bfs(u,adj):
            q=[u];seen={u}
            for v in q:
                for t in adj[v]:
                    if t not in seen:seen.add(t);q.append(t)
            return seen
        sets=[(i,j,x,y,bfs(j,a)&bfs(i,b)) for i,j,x,y,c in red if c==1 and i in bfs(j,a)]
        return [(i,j,x,y) for i,j,x,y,c in red if c==0 and any(i in u and j in u for *_,u in sets)],[(i,j,x,y) for i,j,x,y,u in sets]
def minima(n,name):
    moves,one=check(name)
    adj=defaultdict(list)
    for i,j,x,y in moves:adj[i].append((j,x))
    M=(1<<n)-1
    shift={1:1,2:n//2,4:pow(4,-1,n)}[name]
    for a,b,x,y in one:
        stack=[(1,b,x)]
        while stack:
            i,j,v=stack.pop()
            if i==n:
                if j==a:
                    yield min((v<<t)%M for t in range(n))
            else:
                for h,w in adj[j]:
                    stack.append((i+1,h,v+(w<<((shift*i)%n))))
def data(n,name=4):
    M=(1<<n)-1
    u=n//4
    d=[0,13*pow(3,-1,M)%M,(3<<(n//2-1))-1,0,(1<<(2*u+1))-(1<<(u+1))+1][name]
    low=sorted(minima(n,name))
    assert len(low)==len(set(low))
    assert all(x.bit_count()+((-d*x)%M).bit_count()==n//2+1 for x in low)
    E={(j<<t)%M for j in low for t in range(n)}
    return d,low,E
def triples(E,n,r):
    T=[]
    M=(1<<n)-1
    for x in E:
        for y in E:
            if y<=x:continue
            z=(-r-x-y)%M
            if z>y and z in E:T.append((x,y,z))
    return T
if __name__=='__main__':
 for name in (1,2,4):
    m,o=check(name)
    print(name,len({i for i,j,x,y in m}),len(m),len(o),flush=True)
    if name==4:
        print('edges',m,o)
 for n in range(9,20,2):
    d,L,E=data(n)
    print(n,d,len(L),L[:16])
    print([(x,len(T)) for x in L if len(T:=triples(E,n,x))%2])
