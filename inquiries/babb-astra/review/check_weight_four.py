"""Supplementary checks of the double-step and projection input arguments."""
from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
from io import StringIO
from itertools import combinations
from math import gcd, isqrt
from pathlib import Path
from subprocess import check_output
import csv

if not __debug__:
    raise SystemExit('Run with assertions enabled.')
ROOT = Path(__file__).resolve().parent
FOUR = '60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca'


def rows(name, digest):
    file = f'inquiries/babb-gemini/quartic-four-residue/{name}'
    data = check_output(['git', 'show', FOUR+':'+file], cwd=ROOT)
    assert sha256(data).hexdigest() == digest
    return list(csv.DictReader(StringIO(data.decode('ascii'))))


def binary_paths():
    certificates = rows('paths.csv', '7061580284140d5b0052d7f0e17629ce0dbb2269229f022f9dc207d91477db58')
    count = Counter()
    for row in certificates:
        e, a, b, c = (int(row[k]) for k in ('e','a','b','c'))
        offsets = tuple(x % e for x in (0,a,b,c))
        assert len(set(offsets)) == 4 and gcd(e,gcd(a,gcd(b,c))) == 1
        k = int(row['k'])
        if k:
            assert gcd(k,e) == 1
            sites = sorted(x*k % e for x in offsets)
            gaps = [(sites[(i+1)%4]-x) % e for i,x in enumerate(sites)]
            big = max(gaps)
            assert gaps.count(big) == 1 and 2*big < e
            start, inv = sites[gaps.index(big)], pow(k,-1,e)
            word = {(start+j)*inv % e for j in range(big)}
            flip = start*inv % e
            steps = [(start-j+h)*inv % e for j in range(1,k+1) for h in (0,big)]
            count['interval'] += 1
        else:
            word = {i for i in range(e) if int(row['y']) >> i & 1}
            flip = int(row['bit'])
            steps = list(map(int,row['steps'].split()))
            count['listed'] += 1
        def mono(bits):
            return {i for i in range(e) if len({(i+j)%e in bits for j in offsets}) == 1}
        assert not mono(word) and mono(word ^ {flip}) == {0}
        target = {(i-1)%e for i in word}
        for step in steps:
            word.symmetric_difference_update({step})
            assert not mono(word)
        assert word == target
    assert count == dict(interval=538,listed=24)
    table = rows('sieve.csv','daf16d67179dc5436c54e81f38c6c3525561a1181876bce6514a9cfb20657e7b')
    totals = Counter()
    assert [int(r['e']) for r in table] == list(range(8,129))
    for r in table:
        nums = {k:int(v) for k,v in r.items() if k != 'e'}
        assert nums['large_prime']+nums['smooth'] == nums['pairs']
        assert sum(nums[k] for k in 'CBGPLFZ') == nums['candidates']
        totals.update(nums)
    assert (totals['pairs'],totals['smooth'],totals['candidates'],totals['Z']) == (601811,1762,2899,562)
    print('Binary connections',dict(count),'finite table',totals['pairs'],totals['candidates'])


def multiply(seq):
    out = 1
    for x in seq:
        out *= x
    return out


def polynomial_costs():
    def algebraic_mul(a,b):
        e = len(a)
        out = [0]*e
        for i,x in enumerate(a):
            for j,y in enumerate(b):
                wraps,k = divmod(i+j,e)
                out[k] += x*y*(1 << wraps)
        return out
    for e in range(1,17):
        one = [1]+[0]*(e-1)
        H = [one.copy()]+[[0]*e for _ in range(e)]
        numerator = denominator = one
        for i in range(e):
            w = [0]*e
            w[i] = 1
            for j in range(1,e+1):
                H[j] = [a+b for a,b in zip(H[j],algebraic_mul(w,H[j-1]))]
            p = [0]*e
            p[i] = 2
            p[0] -= 1
            q = [0]*e
            q[(i+1)%e] = 1 << ((i+1)//e)
            q[0] -= 1
            numerator = algebraic_mul(numerator,p)
            denominator = algebraic_mul(denominator,q)
        assert algebraic_mul(H[e],denominator) == numerator
    def homogeneous(degrees,r):
        h = [F(1)]+[F(0)]*r
        for d in degrees:
            for i in range(1,r+1):
                h[i] += d*h[i-1]
        return h[r]
    tests = 0
    for n in range(1,6):
        weights = [F(1+i,3) for i in range(2*n)]
        degrees = [F(2*n+i+1) for i in range(n)]
        for kappa in (0,2):
            cut_sum = F(0)
            for k in range(n+1):
                for removed in combinations(range(2*n),k):
                    keep = [w for i,w in enumerate(weights) if i not in removed]
                    cut_sum += kappa**k*multiply(degrees)*homogeneous(degrees,n-k)/multiply(keep)
            numerator = [F(1)]+[F(0)]*n
            for w in weights:
                for j in range(n,0,-1):
                    numerator[j] += kappa*w*numerator[j-1]
            expected = multiply(degrees)/multiply(weights)*sum(numerator[k]*homogeneous(degrees,n-k) for k in range(n+1))
            assert cut_sum == expected
            tests += 1
    print('Exact algebraic C_e identities',16,'mixed-volume coefficient identities',tests)


# Direct arithmetic in F_8192, certified by a complete multiplicative cycle.
ORDER = 8191
assert all(ORDER % i for i in range(2,isqrt(ORDER)+1))
EXP,LOG = [],[-1]*(ORDER+1)
x = 1
for i in range(ORDER):
    assert LOG[x] == -1
    LOG[x] = i
    EXP.append(x)
    x <<= 1
    if x > ORDER:
        x ^= 0x201b
assert x == 1


def mul(a,b):
    return EXP[(LOG[a]+LOG[b]) % ORDER] if a and b else 0


def div(a,b):
    assert b
    return EXP[(LOG[a]-LOG[b]) % ORDER] if a else 0


def frob(a,power):
    return EXP[(LOG[a] << (power % 13)) % ORDER] if a else 0


def prod(seq):
    out = 1
    for x in seq:
        out = mul(out,x)
    return out


def det(matrix):
    matrix = [list(r) for r in matrix]
    value = 1
    for j in range(len(matrix)):
        pivot = next((i for i in range(j,len(matrix)) if matrix[i][j]),None)
        if pivot is None:
            return 0
        matrix[j],matrix[pivot] = matrix[pivot],matrix[j]
        value = mul(value,matrix[j][j])
        for i in range(j+1,len(matrix)):
            if matrix[i][j]:
                factor = div(matrix[i][j],matrix[j][j])
                for k in range(j,len(matrix)):
                    matrix[i][k] ^= mul(factor,matrix[j][k])
    return value


def allowed(e,m,h):
    b = (0,1,m,h)
    sums = {(x+y)%e for x in b for y in b}
    excluded = {(x-y)%e for x in sums for y in sums}
    return [k for k in range(4,e-3) if k not in excluded and
            (not (min(m,h) == 2 or max(m,h) in (min(m,h)+1,2*min(m,h))) or e < 3*k < 2*e)]


def solve_logs(e,a,m,h,p,q,k,seed):
    slots,lifts = (0,1,m,h),(0,0,p,q)
    pivots = []
    for z in (0,k):
        for origin,move in enumerate(slots):
            j = (z-move)%e
            row = [0]*e
            for i,d in enumerate(slots):
                if i != origin:
                    row[(j+d)%e] += pow(2,lifts[i]+a*((j+d)//e),ORDER)
            row = [v % ORDER for v in row]
            for i,old in pivots:
                b = row[i]
                row = [(x-b*y)%ORDER for x,y in zip(row,old)]
            i = next((i for i,x in enumerate(row) if x),None)
            assert i is not None
            b = pow(row[i],-1,ORDER)
            pivots.append((i,[x*b%ORDER for x in row]))
    z = [(seed*(j+31)**3+j*j*17)%ORDER for j in range(e)]
    for i,row in reversed(pivots):
        z[i] = -sum(x*y for j,(x,y) in enumerate(zip(row,z)) if j != i)%ORDER
    return [EXP[t] for t in z]


def compare(e,a,m,h,p,q,k):
    slots,lifts = (0,1,m,h),(0,0,p,q)
    block = {(k-d)%e for d in slots}
    r = min(block)
    assert 0 < r < k and r not in slots
    for seed in range(1,30):
        x = solve_logs(e,a,m,h,p,q,k,seed)
        y = [0]*e
        y[k] = EXP[7*seed]
        rows = []
        for j in range(e):
            terms,positions = [],[]
            for d,lift in zip(slots,lifts):
                wraps,i = divmod(j+d,e)
                exponent = lift+a*wraps
                z,w = frob(x[i],exponent),frob(y[i],exponent)
                terms.append((1,z,w ^ 1,z ^ w))
                positions.append((i,exponent == 0))
            value = 0
            for t in range(4):
                value ^= prod(term[t] for term in terms)
            assert not value
            row = [0]*e
            for slot,(i,tight) in enumerate(positions):
                if tight:
                    row[i] ^= (prod(terms[b][2] for b in range(4) if b != slot) ^
                               prod(terms[b][3] for b in range(4) if b != slot))
            rows.append(row)
        outside = [j for j in range(e) if j not in block]
        diagonal = prod(rows[j][j] for j in outside if j)
        if not diagonal:
            continue
        columns = [i for i in outside if i]+[r]
        direct = det([[rows[i][j] for j in columns] for i in outside])
        signal = [0]*e
        signal[r] = 1
        for j in range(r-1,-1,-1):
            P = prod(frob(x[(j+d)%e],lift+a*((j+d)//e))
                     for d,lift in zip(slots[1:],lifts[1:]))
            assert bool(P ^ 1) == bool(j)
            for d,lift in zip(slots[1:],lifts[1:]):
                if not lift and j+d <= r:
                    signal[j] ^= mul(1 ^ div(mul(x[j],P),x[j+d]),signal[j+d])
            if j:
                signal[j] = div(signal[j],1 ^ P)
        assert direct == mul(diagonal,signal[0])
        if direct:
            return 1+int(not p and m <= r)+int(not q and h <= r)
    raise AssertionError(('No generic sample',e,a,m,h,p,q,k))


def block_initial_forms():
    count = 0
    for p in (3,5,7):
        for length in range(1,4):
            for u in range(1,2*length+1):
                for v in range(u,2*length+1):
                    for b in range(p):
                        for c in range(p):
                            if u == v and b == c:
                                continue
                            for eta in (0,1):
                                i = length-1
                                monomials = set()
                                for j in range(p):
                                    future = {}
                                    for step,shift in ((u,b),(v,c)):
                                        wraps,layer = divmod(i+step,length)
                                        slot = layer*p+(j+shift+wraps*eta)%p
                                        future[slot] = future.get(slot,0)+(1 << wraps)
                                    for central in (j,(j+1)%p):
                                        term = future.copy()
                                        slot = i*p+central
                                        term[slot] = term.get(slot,0)+1
                                        term = tuple(sorted(term.items()))
                                        monomials.symmetric_difference_update({term})
                                assert monomials
                                count += 1
    print('Nonzero initial forms of double-central determinants',count)


def paths():
    cases = Counter()
    for e,a in ((73,1),(77,3),(89,92)):
        assert gcd(e,a) == 1
        for m,h,p,q in ((2,4,0,0),(2,3,0,1),(3,4,0,0),(3,6,0,0),
                         (5,8,0,0),(7,2,0,2),(e-2,e-1,0,0),
                         (3,e-1,0,1),(2,e-1,0,0),(3,e-3,0,1),
                         (e//3-2,e//3+3,0,0)):
            keep = allowed(e,m,h)
            assert keep
            for k in sorted({min(keep),max(keep),min(keep,key=lambda k:abs(2*k-e))}):
                cases[compare(e,a,m,h,p,q,k)] += 1
    assert all(cases[k] for k in (1,2,3))
    print('Direct characteristic-two path determinants by first moves',dict(cases))


def projections():
    ratios = windows = reductions = 0
    primes = [p for p in range(3,128) if all(p % i for i in range(2,isqrt(p)+1))]
    for p in primes:
        for m in (2**6,p*35,p*p*12,3*5*7*11):
            for length in range(-60,61):
                if not length:
                    continue
                common = gcd(length,m)
                D = 1
                while common % p == 0:
                    common //= p
                    D *= p
                assert gcd(length//common,m//common) == D and gcd(common,p) == 1
                for t in (0,1,2,19,m//2,m-1):
                    r = (length*t+m//2)%m-m//2
                    assert r % common == 0
                    assert (length//common*t-r//common) % (m//common) == 0
                    reductions += 1
        if p < 23:
            continue
        radius = span = 0
        for beta in range(p):
            centered,circular = [],[]
            for a in range(1,p):
                b = a*beta % p
                x,y = sorted((a,b))
                circular.append(p-max(x,y-x,p-y))
                aa,bb = (a+p//2)%p-p//2,(b+p//2)%p-p//2
                centered.append((max(abs(aa),abs(bb)),max(0,aa,bb)-min(0,aa,bb)))
            r,s = min(v[0] for v in centered),min(v[1] for v in centered)
            assert s == min(circular) and 23*r <= 4*p and 23*s <= 5*p
            radius,span = max(radius,r),max(span,s)
            ratios += 1
        for d in range(14,6*p+1):
            for c in range(-(p//2),p//2+1):
                if not c:
                    continue
                lo = -((p*d+2*c)//(2*p))
                hi = lo+d-1
                assert max(abs(c+p*lo),abs(c+p*hi))*2 <= p*d
                assert max(abs(lo),abs(hi)) <= d
                assert gcd(c,p) == 1 and c+p*lo and c+p*hi
                windows += 1
            assert max(F(radius,p)+F(1,2*d)+F(1,6*p),
                       max(F(span,p),F(span,2*p)+F(3,2*d)+F(1,6*p))+F(3,2000)) < F(23,100)
        assert F(248071,10000)*F(3,2000)+F(40032,10000)*F(23,100) < 1
    assert ratios == 1643 and windows == 795924
    print('Prescribed-residue ratios',ratios,'integer windows',windows,'signed gcd reductions',reductions)


if __name__ == '__main__':
    binary_paths()
    polynomial_costs()
    block_initial_forms()
    paths()
    projections()
    print('All supplementary weight-four checks passed.')
