"""A direct check of the two-interval spectral polynomial and nullity.

Run under Python 3.10 or later. The proof is independent of this check.
"""
from collections import Counter
from math import gcd

if not __debug__:
    raise RuntimeError('Keep assertions enabled')


def field(n):
    """Find a modulus with a primitive residue X."""
    mask = (1 << n) - 1
    for tail in range(1, mask, 2):
        value, powers = 1, []
        while True:
            powers.append(value)
            value <<= 1
            if value > mask:
                value ^= (1 << n) | tail
            if value == 1:
                break
        if len(powers) == mask:
            # X is a unit and its powers visit every nonzero residue.
            assert set(powers) == set(range(1, mask + 1))
            return tail, powers
    raise AssertionError

from itertools import product


def patterns(n,r,t,e):
    """One representative per cyclic orbit of contributing permutations."""
    steps = tuple(range(r+1))+tuple(range(t,t+e+1))

    def visit(values, used):
        i = len(values)
        if i==n:
            if values==min(values[j:]+values[:j] for j in range(n)):
                yield values
            return
        for j in steps:
            col = 1<<((i+j)%n)
            if not used&col:
                yield from visit(values+(j,),used|col)
    return list(visit((),0))


def test(n,r,t,e):
    size = (1<<n)-1
    tail, powers = field(n)
    tr = []
    for j in range(size):
        x = 0
        for i in range(n):
            x ^= powers[(j<<i)%size]
        assert x in (0,1)
        tr.append(x)
    steps = tuple(range(r+1))+tuple(range(t,t+e+1))
    mon = patterns(n,r,t,e)
    target = None
    for a in range(1,n):
        # Fixed positions 0,t have coefficient 1. For all positions the
        # discrete logarithm -1 denotes coefficient 0, and log 0 denotes 1.
        homes = [[0] if j in (0,t) else range(0 if j in (r,t+e) else -1,size)
                 for j in steps]
        terms = []
        for row in mon:
            weights = tuple(sum(1<<((a*i)%n) for i,c in enumerate(row) if c==j)
                            for j in steps)
            pos = (sum(row)//n)*(n+1)+sum(c>=t for c in row)
            terms.append((1<<pos,[(j,w) for j,w in enumerate(weights)
                                   if steps[j] not in (0,t) and w>0]))
        freq = Counter()
        for logs in product(*homes):
            # One cyclic orbit contributes an absolute trace. For a fixed
            # permutation the monomial is binary, hence equals its trace.
            f = 0
            for bit,weights in terms:
                v=0
                for j,w in weights:
                    if logs[j]<0:
                        break
                    v += logs[j]*w
                else:
                    if tr[v%size]:
                        f ^= bit
            rows = [0]*n
            for i in range(n):
                v = 0
                for c,j in zip(logs,steps):
                    if c>=0:
                        v ^= powers[(c+(i<<((a*j)%n)))%size]
                while v:
                    b=v.bit_length()-1
                    if rows[b]:
                        v ^= rows[b]
                    else:
                        rows[b]=v
                        break
            dim=rows.count(0)
            assert f.bit_count()%2 == int(dim==0)
            freq[f,dim]+=1
        if target is None:
            target=freq
        assert freq==target, (n,r,t,e,a)
    vertical=sum(c for (f,d),c in target.items()
                 if all(sum((f>>(i*(n+1)+j))&1 for i in range(n))%2==0
                        for j in range(n+1)))
    print(f'n={n}, r={r}, t={t}, e={e}, {sum(target.values())} arrays, '
          f'{vertical} with vertical fiber at x=1 per generator')


for args in [(5,1,3,1),(5,2,3,1),(5,1,2,2),(7,1,3,1),(7,2,4,0)]:
    test(*args)

# Repeated vertical fiber: n=7, r=e=2, t=4. For the same coefficients
# in both blocks M=(I+A*T+B*T^2)(I+w*T^4), so its polynomial is
# (1+x)^2(1+x^4*w^7) in each of the following two examples.
def repeated():
    n,r,e,t=7,2,2,4
    _, powers = field(n)
    size = len(powers)
    logs = {x:i for i,x in enumerate(powers)}
    mon = patterns(n,r,t,e)
    for a in range(1,n):
        # In the second example the first factor vanishes on 1 and X.
        s = 1<<a
        c = powers[s%size]
        d = powers[(s*s)%size]
        den = logs[c^d]
        for A,B,expected_dim in [(-1,0,1),((logs[d^2]-den)%size,
                                          (logs[c^2]-den)%size,2)]:
            coeff = (0,A,B,None,0,A,B)
            terms = Counter()
            for row in mon:
                if any(coeff[j]<0 for j in row):
                    continue
                exp = sum(coeff[j]<<((a*i)%n) for i,j in enumerate(row))
                val = 0
                for i in range(n):
                    val ^= powers[(exp<<i)%size]
                assert val in (0,1)
                if val:
                    terms[sum(row)//n,sum(c>=t for c in row)] ^= 1
            assert +terms==Counter({(0,0):1,(2,0):1,(4,7):1,(6,7):1})
            roots = 0
            for i in range(size):
                v = 0
                for j,z in enumerate(coeff[:3]):
                    if z>=0:
                        v ^= powers[(z+(i<<((a*j)%n)))%size]
                roots += v==0
            assert roots+1==1<<expected_dim
    print('n=7, r=e=2, t=4, repeated vertical fiber, generic coranks 1 and 2 verified')


repeated()
