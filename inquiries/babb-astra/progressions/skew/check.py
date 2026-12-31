"""Verify saved witnesses and compare a learned solver schedule with fresh runs."""
import csv
import os
import subprocess
import sys
from pathlib import Path

if not __debug__:
    raise SystemExit("Run with assertions enabled.")

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from verify import check_collision
from run import compile_solver

def main():
    rows = list(csv.reader((HERE/'samples.csv').open()))
    assert rows.pop(0) == ['n','t','tail','x','y'] and len(rows)==6
    masks = set()
    for n,t,tail,x,y in rows:
        assert (int(n),int(t),int(tail))==(83,37,149)
        masks.add(check_collision(83,37,149,x,y))
    assert len(masks)==6
    out=HERE/'build'
    out.mkdir(exist_ok=True)
    exe=compile_solver(83,4,out)
    z=min(masks)
    assert z==18
    fresh=subprocess.run([exe,'9','1',str(z),'3500'],text=True,capture_output=True)
    assert fresh.returncode==0, fresh.stderr
    line,=csv.reader(fresh.stdout.splitlines())
    assert check_collision(83,37,149,*line[3:])==z
    schedule=out/'check-order.txt'
    env=dict(os.environ,SKEW_LEARN=str(schedule))
    taught=subprocess.run([exe,'9','1',str(z),'3500'],env=env,text=True,capture_output=True)
    assert taught.returncode==0 and taught.stdout==fresh.stdout
    env=dict(os.environ,SKEW_REPLAY=str(schedule))
    replay=subprocess.run([exe,'9','1',str(z),'3500'],env=env,text=True,capture_output=True)
    assert replay.returncode==0 and replay.stdout==fresh.stdout
    failed=subprocess.run([exe,'9','0','2','3500'],text=True,capture_output=True)
    assert failed.returncode==2 and not failed.stdout
    print('Six samples, scalar arithmetic, a fresh positive trial and pivot replay verified.')

if __name__=='__main__':
    main()
