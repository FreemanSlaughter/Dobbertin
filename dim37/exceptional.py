"""Generate the exceptional-row exponents or their certificates.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
import subprocess
import sys

H = 616318177
R = 223
M = H*R
indices = [e + H*(((s-e)*pow(H,-1,R))%R) for e in (1,H-1) for s in range(1,R)]
assert len(set(indices))==444 and indices[0]==1 and indices[-1]==M-1


def generate(binary):
    tasks = ''.join(f'37 63 {d}\n' for d in indices[222:-1])
    lines = subprocess.check_output([binary],input=tasks,text=True).splitlines()
    assert len(lines)==221
    # At k=0 the same disjoint pairs work for every s, since
    # C_255 = 130331794061 = 0 modulo r. Use x_255+1 and 0.
    for d in indices[:222]:
        print(f'{d},101059803408,0')
    for d,line in zip(indices[222:-1],lines):
        n,d0,x,y = map(int,line.split(','))
        assert n==37 and d0==d and (x^y)>1
        print(f'{d},{x},{y}')


if __name__=='__main__':
    if len(sys.argv)==3 and sys.argv[1]=='generate':
        generate(Path(sys.argv[2]).resolve())
    else:
        assert len(sys.argv)==1
        for d in indices:
            print(d)
