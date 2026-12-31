#!/usr/bin/env python3
"""Generate the sparse endpoint certificates in increasing prime order."""
from itertools import combinations
from collections import Counter
from gzip import GzipFile
from multiprocessing import Pool
import os

def reps(p):
    done=set()
    for i,j in combinations([x for x in range(p) if x!=1],2):
        S=tuple(sorted((1,i,j)))
        if S in done:continue
        yield S
        for a in S:
            if a:done.add(tuple(sorted((b*pow(a,-1,p))%p for b in S)))
def cay(p,S):
    even={0}
    odd=set(S)
    first={a:0 for a in odd}
    for d in range(1,p+1):
        even={(a+b)%p for a in odd for b in S}
        odd={(a+b)%p for a in even for b in S}
        for a in odd:first.setdefault(a,d)
        if 0 in even:return d,first


N=8191
E=[1]
for _ in range(N-1):
    x=E[-1]<<1
    if x&8192:x^=8219
    E.append(x)
assert len(set(E))==N
L=[None]*(N+1)
for i,w in enumerate(E):L[w]=i
E*=10
def mul(x,y):
    return 0 if not x or not y else E[L[x]+L[y]]
def div(x,y):
    assert y
    return E[L[x]-L[y]] if x else 0
def sqr(x):
    return E[2*L[x]] if x else 0

# The binary field has primitive element T modulo T^13+T^4+T^3+T+1.
# Solve monomial restrictions on its multiplicative exponents.
def solve(rows):
    piv={}
    for row in rows:
        f=Counter(row)
        while f:
            k=min(f)
            if k not in piv:
                c=pow(f[k],-1,N)
                piv[k]={j:(a*c)%N for j,a in f.items()}
                break
            c=f[k]
            for j,a in piv[k].items():
                b=(f.get(j,0)-a*c)%N
                if b:f[j]=b
                else:f.pop(j,None)
    return piv

def fill(p,piv,seed):
    z=[]
    a=seed
    for i in range(2*p):
        a=(a*1664525+1013904223)&0xffffffff
        z.append(1+((a>>8)%(N-1)))
    for k in sorted(piv,reverse=True):
        z[k]=(-sum(a*z[j] for j,a in piv[k].items() if j!=k))%N
        if not z[k]:return None
    return z

def slots(p,S):
    f=[((i,),tuple(p+(i+s)%p for s in S)) for i in range(p)]
    g=[((p+i,),tuple((i+s)%p for s in S)) for i in range(p)]
    return f+g
def restrictions(p,S,active,skip=()):
    rows=[]
    for i,(a,b) in enumerate(slots(p,S)):
        if i in skip:continue
        if active in a+b:
            rows.append([j for j in a+b+(b if i<p else ()) if j!=active])
    return rows

def conditions(p,S,kind,t):
    # Each witness is at a point on Y_0. For kind D the second site is X_t.
    if kind=='YY':
        return restrictions(p,S,p)+restrictions(p,S,p+t)
    if kind in ('D','H','B','O'):
        return restrictions(p,S,p)+restrictions(p,S,t,[i for i,(a,b) in enumerate(slots(p,S)) if p in a+b])
    raise ValueError(kind)

def check_zero(p,S,z,critX,critY):
    for i in range(p):
        w=(i+S[0])%p,(i+S[1])%p,(i+S[2])%p
        if ((z[w[0]]+z[w[1]]+z[w[2]])%N==0)!=(i in critX):return False
        if ((z[p+w[0]]+z[p+w[1]]+z[p+w[2]])%N==0)!=(i in critY):return False
    return True

def asym(p,S):
    return any((-s)%p not in S for s in S)

def orient(p,S,z,t):
    # Apply D, then shift Y_t back to Y_0.
    return [(2*z[p+(i+t)%p])%N for i in range(p)]+[z[(i+t)%p] for i in range(p)]

def shift(p,z,t):
    return [z[j+(i+t)%p] for j in (0,p) for i in range(p)]
def active(p,S,z,w=2):
    # One tangent direction, built with fixed binary field values 2,4,16.
    I=[(-a)%p for a in S]
    vals=[2,4,16]
    if not asym(p,S):
        v=E[z[p]]
        c=[div(1^div(sqr(v),E[z[i]]),w)^1^div(v,E[z[i]]) for i in I]
        if not c[-1]:return None
        vals[-1]=div(mul(c[0],vals[0])^mul(c[1],vals[1]),c[2])
    return dict(zip(I,vals))

def response(p,S,z,kind,t,depth=9999,w=2):
    # Iterate linearized rows on shortest paths toward the active X sites.
    src=active(p,S,z,w)
    if src is None:return False
    Xseen=set(src)
    Yseen={0}
    if kind=='YY':Yseen.add(t)
    if kind in ('D','H'):Xseen.add(t)
    for d in range(min(p,depth)):
        Yfront={}
        for i,u in src.items():
            for a in S:
                j=(i-a)%p
                if j in Yseen:
                    continue
                P=sum(z[(j+b)%p] for b in S)
                weight=div(1^E[z[p+j]+P-z[i]],1^E[P])
                Yfront[j]=Yfront.get(j,0)^mul(weight,u)
        if kind=='YY' and any((t+a)%p in src for a in S):
            c=E[z[p+t]]
            u=0
            for a in S:
                i=(t+a)%p
                u ^= mul(src.get(i,0),1^div(c,E[z[i]]))
            return (d+1) if u else False
        if kind in ('D','H') and any((t+a)%p in Yfront for a in S):
            u=0
            for a in S:
                j=(t+a)%p
                u ^= mul(sqr(Yfront.get(j,0)),1^div(E[z[t]],sqr(E[z[p+j]])))
            return (d+1) if u else False
        Yseen.update(Yfront)
        src={}
        for j,v in Yfront.items():
            for a in S:
                i=(j-a)%p
                if i in Xseen:continue
                P=sum(z[p+(i+b)%p] for b in S)
                weight=div(1^E[z[i]+2*(P-z[p+j])],1^E[2*P])
                src[i]=src.get(i,0)^mul(weight,sqr(v))
        if not src:break
        Xseen.update(src)
    return False

def attempt(p,S,kind,t,tries=5):
    rows=conditions(p,S,kind,t)
    piv=solve(rows)
    if kind in ('H','O'):
        shared=[i for i,(a,b) in enumerate(slots(p,S)) if p in a+b and t in a+b]
        assert len(shared)==1
        base=restrictions(p,S,p,shared)+restrictions(p,S,t,shared)
        if len(solve(base))!=6:return 'rank'
    if kind=='B':
        # Two shared rows, F_t and G_0. Require independent product coordinates.
        base=restrictions(p,S,p,[t,p])+restrictions(p,S,t,[t,p])
        e=[a for a in S if a!=t]
        f=[p+(t+a)%p for a in S if (t+a)%p]
        if len(solve(base+[e,f]))!=6:return 'rank'
    Xcrit={0,t} if kind=='YY' else {0}
    Ycrit={t} if kind in ('D','H') and (-t)%p not in S else set()
    state='zero'
    d=cay(p,S)[0] if kind in ('D','H') else p
    for seed in range(1,tries+1):
        z=fill(p,piv,seed)
        if z is None:continue
        if state=='zero':state='crit'
        if not check_zero(p,S,z,Xcrit,Ycrit):continue
        if state=='crit':state='active'
        if not active(p,S,z):continue
        if state=='active':state='response'
        n=response(p,S,z,kind,t,d if kind in ('D','H') else p) if kind not in ('B','O') else 1
        if not n:continue
        m=0
        if kind in ('D','YY'):
            zz=orient(p,S,z,t) if kind=='D' else shift(p,z,t)
            m=response(p,S,zz,kind,(-t)%p,d if kind=='D' else p)
            if not m:continue
        data=' '.join(f'{i}:{z[i]}' for i in sorted(piv))
        return kind,t,seed,data
    return state

def audit(p,S,tries=5):
    ell,f=cay(p,S)
    tlist=sorted([x for x in range(1,p) if x in f and p-x in f],key=lambda x:f[x]+f[p-x])
    states=set()
    for t in tlist:
        if t>p-t and (f[t]==f[p-t]==0 or f[t]*f[p-t]):continue
        if f[t]*f[p-t]:
            step=attempt(p,S,'D',t,tries)
            if not isinstance(step,str):return [step]
            states.add('D:'+step)
        if not f[t] and not f[p-t]:
            step=attempt(p,S,'B',t,tries)
            step2=attempt(p,S,'B',p-t,tries)
            if not isinstance(step,str) and not isinstance(step2,str):return [step,step2]
            states.add('B:'+str(step if isinstance(step,str) else step2))
    if not any(p-x in S for x in S):
        for t in tlist:
            if not f[t] and f[p-t]:
                step=attempt(p,S,'H',t,tries)
                step2=attempt(p,S,'O',p-t,tries)
                if not isinstance(step,str) and not isinstance(step2,str):return [step,step2]
                states.add('H:'+str(step if isinstance(step,str) else step2))
    if 0 in S:
        center=attempt(p,S,'B',0,tries)
        if isinstance(center,str):return 'B0:'+center
        diff={(a-b)%p for a in S for b in S}
        for t in range(1,(p+1)//2):
            if t in diff:continue
            step=attempt(p,S,'YY',t,tries)
            if not isinstance(step,str):return [center,step]
            states.add('YY:'+step)
    return '/'.join(sorted(states)) or 'none'


def generate(p):
    out=[]
    for S in reps(p):
        a,b,c=S
        steps=audit(p,S,25)
        if isinstance(steps,str):
            raise RuntimeError((p,S,steps))
        for kind,t,seed,data in steps:
            out.append(f'{p},{a},{b},{c},{kind},{t},{seed},{data}\n')
    return ''.join(out).encode('ascii')

if __name__=='__main__':
    primes=[p for p in range(5,152) if all(p%d for d in range(2,p))]
    with Pool(int(os.environ.get('JOBS','2'))) as pool:
        with GzipFile(filename='',mode='wb',fileobj=__import__('sys').stdout.buffer,mtime=0) as out:
            out.write(b'p,a,b,c,type,t,seed,replace\n')
            for rows in pool.imap(generate,primes):
                out.write(rows)
