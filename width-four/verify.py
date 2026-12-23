"""Check the six-length reduction directly over small binary fields."""
from collections import Counter
from math import gcd


def check(n,p):
    q = 1 << n
    m = q-1

    def mul(x,y):
        z = 0
        while y:
            z ^= x << ((y & -y).bit_length()-1)
            y &= y-1
        while z >= q:
            z ^= (q+p) << (z.bit_length()-n-1)
        return z

    for base in range(2,q):
        table = [1]
        while len(table) <= m:
            x = mul(base,table[-1])
            if x == 1:
                break
            table.append(x)
        if len(table) == m:
            break
    assert len(set(table)) == m and x == 1
    log = {x:i for i,x in enumerate(table)}

    def power(x,k):
        return 0 if x == 0 else table[log[x]*k % m]

    def ratio(x,y):
        return table[(log[x]-log[y]) % m]

    def raw(s):
        counts = Counter()
        for x in range(2,q,2):
            d = ratio(power(x,s**4)^x,power(x,s)^x)
            counts[d] += 1
        dist = Counter(counts.values())
        assert set(dist) <= {1,3,7}
        return (sum(dist.values())+1,4*sum(r*(r-1)*c for r,c in dist.items()),
                8*sum(r*(r-1)*(r-3)*c for r,c in dist.items()))

    def reduction(a):
        s = 1 << a
        inv = pow(s-1,-1,m)
        lift = {x^power(x,s):x for x in range(q)}
        assert len(lift) == q//2
        powers = Counter()
        total = 0
        for t in range(1,q):
            tt = power(t,s)
            rhs=1^t^power(t,s+1)
            for z in range(1,q):
                if rhs^z^table[(log[z]+log[tt])%m]^power(z,s+1):
                    continue
                total += 1
                v = power(t,inv)
                w = power(ratio(z,t),inv)
                if v not in lift or w not in lift:
                    continue
                y = power(v,pow(s,-1,m))
                if mul(lift[w],y) not in lift:
                    continue
                powers[t] += 1
        assert total == q+1-int(((1+1j)**n+(1-1j)**n).real)
        T2=8*sum(powers.values())
        T3=32*sum(v*(v-1) for v in powers.values())
        assert T2%12 == T3%168 == 0
        return (q//2-T2//12+T3//168,T2,T3)

    observed = []
    for a in range(1,n):
        assert gcd(a,n)==1
        moments=raw(1<<a)
        if n<=11:
            assert reduction(a)==moments
        observed.append(moments)
    assert len(set(observed))==1
    print(n,observed[0],flush=True)


if __name__=='__main__':
    for n,p in ((7,3),(11,5),(13,27),(17,9),(19,39)):
        check(n,p)
