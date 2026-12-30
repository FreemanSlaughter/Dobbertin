"""Verify cubic residual certificates with Python 3.10+ and assertions enabled.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from itertools import product
from pathlib import Path
from subprocess import run
from math import gcd
import csv
import lzma

from sample import sample, mul

TABLE = Path(__file__).with_name('witnesses.csv.xz')
TAILS = {5:5, 7:3, 11:5, 13:27, 17:9, 19:39, 23:33, 25:9,
         29:5, 31:9, 37:63, 41:9, 43:89}


def mod7(v):
    return tuple(x%7 for x in v)


def nine_test():
    """Find the usable operators on the three free rows in dimension nine."""
    vectors = list(product(range(7),repeat=3))
    one = (1,0,0)
    inv = {mod7(mul(z,one)):next(v for v in vectors if mod7(mul(z,v))==one)
           for z in vectors[1:]}
    assert len(inv)==342
    # Powers of X modulo X^3+X+1.
    powers = [1]
    for _ in range(7):
        v = powers[-1]<<1
        powers.append(v^11 if v>=8 else v)
    assert powers.pop()==1 and len(set(powers))==7

    def shift(z):
        return z[1],z[2],2*z[0]%7

    def admissible(op):
        a,b,c = op
        points,seen = [],{}
        for i,z in enumerate(vectors):
            y = shift(z)
            p = tuple((a*u+b*v+c*w)%7 for u,v,w in zip(z,y,shift(y)))
            word = sum(powers[k]<<(3*h) for h,k in enumerate(z+p))
            slope = tuple((u-v)%7 for u,v in zip(p,z))
            for j,(other,s) in enumerate(points):
                if slope[0]==s[0] or slope[1]==s[1] or slope[2]==s[2]:
                    continue
                value = word^other
                if value in seen:
                    assert len({i,j,*seen[value]})==4
                    return True
                seen[value] = (i,j)
            points.append((word,slope))
        return False

    usable = {op for op in vectors if admissible(op)}
    assert len(usable)==288

    def initial(p,q):
        p,q = mod7(p),mod7(q)
        if q not in inv:
            p,q = q,p
        assert q in inv
        w = mod7(mul(p,inv[q]))
        assert mod7(mul(w,q))==p
        return 3 if w in usable else 1
    return initial


def known(n):
    """Conservative skip list. Its completeness is not needed."""
    M,t = (1<<n)-1,(n-1)//2
    v = [(1<<i)+1 for i in range(1,n)]
    v += [(1<<(2*i))-(1<<i)+1 for i in range(1,n)]
    v += [(1<<t)+3, -1, (1<<t)+(1<<((3*t+1)//2 if t%2 else t//2))-1]
    if n%5==0:
        v.append(sum(1<<(n*i//5) for i in (1,2,3,4))-1)
    return {(e<<j)%M for a in v for e in (a,pow(a,-1,M)) for j in range(n)}


def poly_gcd(a,b):
    while b:
        while a.bit_length()>=b.bit_length():
            a ^= b << (a.bit_length()-b.bit_length())
        a,b = b,a
    return a


def field(n,f):
    m = 1<<n
    modulus = m+f
    assert 0<f<m and f%2==1

    def times(a,b):
        out = 0
        while b:
            if b&1:
                out ^= a
            b >>= 1
            a <<= 1
            if a>=m:
                a ^= modulus
        return out

    def power(a,e):
        v = a
        for bit in bin(e)[3:]:
            v = times(v,v)
            if bit=='1':
                v = times(v,a)
        return v

    z = 2
    for i in range(1,n+1):
        z = times(z,z)
        if i<n and n%i==0:
            assert poly_gcd(z^2,modulus)==1
    assert z==2

    def check(e,x,y):
        assert 1<=e<m and gcd(e-1,m-1)==1
        assert 2<=x<m and 2<=y<m and (x^y)>1
        assert power(x,e)^power(x^1,e)==power(y,e)^power(y^1,e)
    return check


def make_batch(n,f,exponents,finder,workers):
    def part(batch):
        text = ''.join(f'{n} {f} {e}\n' for e in batch)
        out = run([finder],input=text,capture_output=True,text=True,check=True)
        rows = [tuple(map(int,r.split(','))) for r in out.stdout.splitlines()]
        assert len(rows)==len(batch)
        for (nn,d,x,y),e in zip(rows,batch):
            assert (nn,d)==(n,e) and x and y
        return rows
    with ThreadPoolExecutor(max_workers=workers) as pool:
        batches = pool.map(part,[exponents[i::workers] for i in range(workers)])
        return sorted(row for rows in batches for row in rows)


def verify(finder=None,workers=1):
    cases = sample()
    initial = nine_test()
    active = {i:initial(p,q) for i,(_,p,q,_,_) in enumerate(cases)}
    assert sum(v==3 for v in active.values())==13862
    print('Dimension nine gives a factor of three for 13862 classes.')
    supplied = {}
    generated = []
    if not finder:
        with lzma.open(TABLE,'rt') as f:
            for row in csv.reader(f):
                n,e,x,y = map(int,row)
                assert (n,e) not in supplied
                supplied[n,e] = x,y
    print('n records uses list_skips reversed neither_unit nonunit_difference remaining',flush=True)
    for n,tail in TAILS.items():
        prime = 5 if n==25 else n
        assert prime>3 and all(prime%i for i in range(2,prime))
        assert n in (prime,prime**2)
        M,rho = (1<<n)-1,1<<pow(3,-1,n)
        assert pow(rho,3,M)==2
        check = field(n,tail)
        skip = known(n)
        jobs = {}
        skipped = reversed_count = neither = nonunit = 0

        def evaluate(z):
            return (z[0]+z[1]*rho+z[2]*rho*rho)%M

        for i,current in active.items():
            if current%prime==0:
                continue
            _,p,q,_,target = cases[i]
            a,b = evaluate(p),evaluate(q)
            if gcd(a-b,M)!=1:
                nonunit += 1
                continue
            if gcd(b,M)!=1:
                if gcd(a,M)!=1:
                    neither += 1
                    continue
                a,b = b,a
                reversed_count += 1
            e = a*pow(b,-1,M)%M or M
            if e in skip:
                skipped += 1
                continue
            jobs.setdefault(e,[]).append(i)
        if finder:
            for nn,e,x,y in make_batch(n,tail,list(jobs),finder,workers):
                supplied[nn,e] = x,y
        for e in sorted(jobs):
            x,y = supplied.pop((n,e))
            check(e,x,y)
            generated.append((n,e,x,y))
            for i in jobs[e]:
                active[i] *= prime
                if active[i]>=cases[i][-1]:
                    del active[i]
        print(n,len(jobs),sum(map(len,jobs.values())),skipped,reversed_count,
              neither,nonunit,len(active),flush=True)
        if n==41:
            for i,val in active.items():
                group,p,q,reason,target = cases[i]
                print('  Remaining',p,q,reason,val,target)
    assert not active and not supplied
    if finder:
        with lzma.open(TABLE,'wt') as f:
            csv.writer(f,lineterminator='\n').writerows(generated)
    print('Verified',len(generated),'ordinary records. Every prime product reached its threshold.')


if __name__=='__main__':
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--finder',help='Optional path to the existing collision finder. Rewrites the table.')
    parser.add_argument('--workers',type=int,default=1,help='Parallel batches during regeneration.')
    args = parser.parse_args()
    verify(args.finder,args.workers)
