# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
from pathlib import Path
def targets():
    M=2**43-1
    def rep(x):
        return min((y<<i)%M for y in (x,pow(x,-1,M)) for i in range(43))
    good={rep(x) for i in range(1,22) for x in (1+2**i,1-2**i+4**i)}
    good.update(map(rep,[2**21+3,2**21+2**32-1,M-1]))
    assert len(good)==44
    candidates={rep(int(x)) for x in Path('orig43.txt').read_text().splitlines()[1:]}
    assert len(candidates)==236 and len(good & candidates)==43
    return sorted(candidates-good)
if __name__=='__main__':
    print(*targets(),sep='\n')
