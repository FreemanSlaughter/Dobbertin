import os, sys, resource, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from subprocess import run
sys.path.insert(0,'.')
from verify import field
w=Path('build/n103')
power=field(103,189)
masks=(2,14,6,10,12,18,24,38,44,56,68,70,92,94,100,122,244,888,2214,10006,104728,1000002,1000032,4567892,103456788)
seen=set()
good=[]
for v in masks:
    if v in seen: continue
    good.append(v)
    for start in (v,power(v,2**103-2),power(v^1,2**103-2)):
        for y in (start,start^1):
            x=y
            for _ in range(103):
                seen.add(x)
                x=power(x,2)
            assert x==y
print(good,len(good),flush=True)
assert len(good)>=20
def job(b):
    file=w/f'rem-{b}.bin'
    if file.exists():return
    while int(Path('/proc/meminfo').read_text().split('MemAvailable:')[1].split()[0])<(20<<20):
        time.sleep(15)
    print(time.ctime(),'start',b,flush=True)
    with (w/f'prep-{b}.log').open('w') as f:
        ret=run(['/usr/bin/time','-f','cpu=%U sec=%e mem=%M','nice','-n','15',w/'checkpoint'],
                env=dict(os.environ,SHORT_WRITE=str(file)),stderr=f,text=True,input=f'103 9 {b}\n')
        print(time.ctime(),'status',b,ret.returncode,flush=True)
    ret.check_returncode()
if len(sys.argv)>1:
    assert (w/'checkpoint').is_file()
    with ThreadPoolExecutor(max_workers=int(sys.argv[1])) as ex:list(ex.map(job,good[2:21]))
