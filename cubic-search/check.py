"""Cubic ratios outside the order-three box that fail both local tests.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from collections import Counter
import csv
from itertools import combinations, product
from math import gcd
from pathlib import Path
from subprocess import run
import sys

if not __debug__:
    raise SystemExit("Use assertions to verify the certificates.")

DATA = Path(__file__).with_name("witnesses.csv")
TAILS = {5:5, 7:3, 11:5, 13:27, 17:9, 19:39, 23:33, 29:5, 31:9, 37:63, 41:9}


def norm(a,b,c):
    return a**3 + 2*b**3 + 4*c**3 - 6*a*b*c


def adj(a,b,c):
    return a*a-2*b*c, 2*c*c-a*b, b*b-a*c


def reduced(p,q):
    a,b,c = p
    d,e,f = adj(*q)
    nums = a*d+2*(b*f+c*e), a*e+b*d+2*c*f, a*f+b*e+c*d
    den = norm(*q)
    h = gcd(den, *nums)*(-1 if den<0 else 1)
    return tuple(x//h for x in (*nums,den))


def lowbit(x):
    return (x & -x) if x else 1 << 50


def standard(a,b,c,d):
    if d != 1:
        return False
    j = min(i + 3*(lowbit(x).bit_length()-1) for i,x in enumerate((a-1,b,c)))
    gold, kasami = [1,0,0], [1,0,0]
    gold[j%3] += 1 << (j//3)
    kasami[j%3] -= 1 << (j//3)
    kasami[(2*j)%3] += 1 << ((2*j)//3)
    return [a,b,c] in (gold,kasami)


def miss(a,b,c,d):
    """Compute the return code of paths/census.cpp with exact integers."""
    assert d>0 and a%2 and d%2
    a -= d
    r,y,x = [v*d for v in adj(a,b,c)]
    w = r + norm(a,b,c)
    if not all((x,y,r,w)):
        return 1
    u,b,c = map(lowbit,(a,b,c))
    e,f = min(b,2*c*c), min(2*c,2*b*b)
    k = u if u<e*f else 1
    s,t = e*y,f*x
    if b>=2*c*c:
        target, other = (r,w) if b==2*c*c else (w,r)
        if target == 2*c*y:
            return 2
        s = c*other
    if c>=b*b:
        target, other = (r,w) if c==b*b else (w,r)
        if target == 2*b*x:
            return 3
        t = b*other
    return 4 if s==k*x else 5 if t==k*y else 0


def bound(p,q):
    def mat(a,b,c):
        return [(a,b,c), (2*c,a,b), (2*b,2*c,a)]

    def det(rows):
        (a,b,c),(d,e,f),(g,h,i) = rows
        return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)

    minors = [abs(det(t)) for t in combinations(mat(*p)+mat(*q),3)]
    assert gcd(*minors)==1
    # Reversing the lexicographic list exchanges complementary triples.
    return sum(x*y for x,y in zip(minors[:10], reversed(minors)))


def box(m):
    return product(range(1,m+1,2), range(-m,m+1), range(-m,m+1))


def cases():
    cutoff = max(abs(norm(*z)) for z in box(8))
    assert cutoff == 5417
    unique = set()
    rational = normal = passes = 0
    for q in box(13):
        for j in range(1,14):
            p = list(q)
            p[j%3] += 1 << (j//3)
            if max(abs(norm(*p)), abs(norm(*q))) <= cutoff:
                continue
            a,b = reduced(p,q), reduced(q,p)
            if not any(a[1:3]):
                rational += 1
                continue
            if standard(*a) or standard(*b):
                assert a==(1,16,0,1)
                normal += 1
                continue
            code = miss(*a)
            assert code == miss(*b)
            if not code:
                passes += 1
                continue
            u,v,s = q
            h = 1 << (j//3)
            x,y,r,wp = [(s,v,u,u+h),(u,2*s,2*v,2*v+2*h),
                         (v,u,2*s,2*s+2*h)][j%3]
            odd = [z//lowbit(z) for z in (x,y,r,wp)]
            assert 0 in odd or len(set(odd))<4
            key = min(a,b)
            assert key not in unique
            unique.add(key)
            yield (j,*q), code, bound(p,q), len(set(odd))==1
    assert (rational,normal,passes)==(8,1,26213)


def known_powers(n):
    """Small-prime standard exponents, including all rotations and inverses."""
    M,t = (1 << n)-1, (n-1)//2
    values = [(1 << i)+1 for i in range(1,n)]
    values += [(1 << (2*i))-(1 << i)+1 for i in range(1,n)]
    values += [(1 << t)+3, -1, (1 << t)+(1 << ((3*t+1)//2 if t%2 else t//2))-1]
    return {(e<<i)%M for v in values for e in (v,pow(v,-1,M)) for i in range(n)}


def mul(x,y,n,f):
    out = 0
    while y:
        out ^= x << ((y & -y).bit_length()-1)
        y &= y-1
    # Every listed tail satisfies twice its degree <= n.
    for _ in range(2):
        high = out >> n
        out ^= high << n
        low = f
        while low:
            out ^= high << ((low & -low).bit_length()-1)
            low &= low-1
    return out


def verify(n,f,e,x,y):
    def power(z):
        value = 1
        for bit in bin(e)[2:]:
            value = mul(value,value,n,f)
            if bit=='1':
                value = mul(value,z,n,f)
        return value
    M = (1 << n)-1
    assert 0 < e <= M and gcd(e-1,M)==1
    assert 2 <= x <= M and 2 <= y <= M and x^y>1
    assert power(x)^power(x^1) == power(y)^power(y^1)


def check(finder=None):
    ratios = list(cases())
    print('Ratios',len(ratios),'by failure code',sorted(Counter(z[1] for z in ratios).items()))
    print('All four signed odd parts equal',sum(z[3] for z in ratios))
    assert len(ratios)==2879 and max(z[2] for z in ratios)==3352068356
    active = {z[0]:[1,z[2]] for z in ratios}
    supplied, generated = {}, []
    if not finder:
        with DATA.open() as f:
            for n,e,x,y in csv.reader(f):
                key = int(n),int(e)
                assert key not in supplied
                supplied[key] = int(x),int(y)
    print('n, records, uses, standard, reversed, neither unit, remaining')
    for n,f in TAILS.items():
        assert n>3 and all(n%i for i in range(2,n)) and 2*(f.bit_length()-1)<=n
        z = 2
        for _ in range(n):
            z = mul(z,z,n,f)
        # Prime n, so X^(2^n)-X and exclusion of the two linear factors suffice.
        assert z==2 and f%2 and f.bit_count()%2==0
        M,rho = (1 << n)-1, 1 << pow(3,-1,n)
        assert pow(rho,3,M)==2
        known = known_powers(n)
        skip = rev = both = 0
        jobs = {}
        for key in active:
            j,u,v,s = key
            q = (u+v*rho+s*rho*rho)%M
            p = (q+pow(rho,j,M))%M
            if gcd(q,M)!=1:
                if gcd(p,M)!=1:
                    both += 1
                    assert n==11 and key==(13,9,5,0) and (p,q)==(345,89)
                    continue
                p,q = q,p
                rev += 1
            e = p*pow(q,-1,M)%M or M
            if e in known:
                skip += 1
            else:
                jobs.setdefault(e,[]).append(key)
        if finder:
            batch = ''.join(f'{n} {f} {e}\n' for e in jobs)
            out = run([finder],input=batch,text=True,capture_output=True,check=True)
            lines = out.stdout.splitlines()
            assert len(lines)==len(jobs)
            for e,line in zip(jobs,lines):
                m,d,x,y = map(int,line.split(','))
                assert (m,d)==(n,e)
                supplied[n,e] = x,y
        for e,keys in jobs.items():
            x,y = supplied.pop((n,e))
            verify(n,f,e,x,y)
            generated.append((n,e,x,y))
            for key in keys:
                active[key][0] *= n
                if active[key][0]>=active[key][1]:
                    del active[key]
        print(n,len(jobs),sum(map(len,jobs.values())),skip,rev,both,len(active),flush=True)
        if n==37:
            print('After 37', active)
    assert not supplied and not active
    if finder:
        with DATA.open('w') as f:
            csv.writer(f,lineterminator='\n').writerows(generated)
    print(len(generated),'records verified. All thresholds reached.')


if __name__=='__main__':
    check(*sys.argv[1:])
