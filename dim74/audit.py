"""Compare restrictions, projected lists and the last three moments.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from math import gcd
from pathlib import Path
from moments import moment, base

q=2**37
M=q-1
N=q+1
H,J=5331,25781083
assert N==H*J


def rotate(e,m):
    return {e*(1<<i)%(2**m-1) for i in range(m)}


def check():
    lines=iter(Path('odd.log').read_text().splitlines())
    assert next(lines)=='m=37 tail=63 generator=6' and next(lines)=='reciprocal=0'
    restricted=set()
    def include(e):
        a=rotate(e,37)
        assert len(a)==37 and not restricted & a
        restricted.update(a)
    include(M-1)
    for e in (262147,262655):
        include(e)
        include(pow(e,-1,M))
    final=set()
    extras=[]
    for gold in (True,False):
        for i in range(1 if gold else 2,19):
            s=1<<i
            e=s+1 if gold else s*s-s+1
            f=pow(e,-1,M)
            include(e)
            include(f)
            row=('G' if gold else 'K')+str(i)
            head,survivors=next(lines).split(' : ')
            nh=1+int(row in ('G2','G18'))
            nj={'G2':2,'G18':3}.get(row,1)
            assert head==f'{row} inverse={int(row=="G18")} H={nh} J={nj}'
            target=(s+(1 if i%2 else -1)) if gold else (s*s+1+(-s if i%2 else s))
            target=min(target,N-target)
            vals=list(map(int,survivors.split()))
            assert vals==[target]+{'G2':[9],'G18':[45812897109]}.get(row,[])
            for t in vals:
                d=e+M*((e-t)*pow(2,-1,N)%N)
                assert d%M==e and d%N==t and gcd(d,M*N)==3
                if t==target:
                    a=rotate(d,74)
                    assert len(a)==74 and not a & final
                    final |= a
                else:
                    extras.append((e,t))
    assert next(lines,None) is None
    assert len(restricted)==2775
    assert Path('inverse.log').read_text().splitlines()==[
        'h=5331 left=1','h=25781083 left=3','residual 45813159255']
    extras.append((pow(262145,-1,M),45813159255))
    for (e,t),k in zip(extras,(5,262145,131073),strict=True):
        assert gcd(t,N)==3 and 0<t<N//2
        x,y=base(37,e,k),moment(37,e,t,k)
        assert (x,y)==(0,1)
        print('e',e,'t',t,'k',k,'subfield',x,'conjugate',y)
    powers=set()
    for i in range(1,74):
        if gcd(i,74)==1:
            s=1<<i
            powers |= rotate(1+s,74) | rotate(1-s+s*s,74)
    assert len(final)==2590 and final==powers
    print('base rotations',len(restricted)//37,'final rotations',len(final)//74,'exponents',len(final))


if __name__=='__main__':
    if not __debug__:
        raise ValueError('Run with assertions enabled')
    check()
