"""Certify primitive arithmetic monodromy by Frobenius cycle types."""
from cycles import cycles, prime, irreducible
from concurrent.futures import ProcessPoolExecutor
import sys,csv
def standard(m):
    d=2*m+1
    return any(d in (2**i+1,4**i-2**i+1) for i in range(1,15))
def possible(m,b,L):
    # Follow the blocks visited by one selected cycle of length t.
    for i,t in enumerate(L):
        for h in range((t+b-1)//b,min(t,m//b)+1):
            if t%h:continue
            # Their union has size bh and every cycle in it visits h blocks.
            sums=1
            for j,u in enumerate(L):
                if j!=i and u%h==0:
                    sums|=sums<<u
            if (sums>>(b*h-t))&1:break
        else:return False
    return True

def work(m,tests=None):
    blocks={b for b in range(2,m//2+1) if m%b==0}
    found=0;rows=[]
    if tests is None:
        tests=[p for p in range(2,65) if irreducible(p)]
    for p in tests:
        L=cycles(m,p)
        if not L:continue
        bad={b for b in blocks if not possible(m,b,L)}
        new=0
        if not found:
            for j in L:
                if prime(j) and j<=m-3 and sum(k%j==0 for k in L)==1:
                    new=found=j
                    break
        if new or bad:
            blocks-=bad
            rows.append((m,p,new,' '.join(map(str,sorted(bad))),' '.join(map(str,L))))
        if found and not blocks:break
    return m,sorted(blocks),found,rows

def main():
    n=int(sys.argv[2]) if len(sys.argv)>2 else 1023
    mlist=[m for m in range(6,n+1,2) if not standard(m)]
    if sys.argv[1:2]==['build']:
        with open('even.csv','w') as output, ProcessPoolExecutor(max_workers=3) as pool:
            writer=csv.writer(output)
            writer.writerow(['m','p','prime','excluded','cycles'])
            count=0
            for m,blocks,found,rows in pool.map(work,mlist):
                if blocks or not found:print('unsolved',m,blocks,found,flush=True)
                else:
                    count+=1
                    writer.writerows(rows);output.flush()
                if m%50==0:print('tested',m,flush=True)
            print('certified',count,'out of',len(mlist))
    else:
        with open('even.csv') as f:
            data=list(csv.DictReader(f))
        good={int(row['m']) for row in data}
        assert good==set(mlist)-{102} and len(good)==497
        for m in sorted(good):
            check=[row for row in data if int(row['m'])==m]
            a,b,c,rows=work(m,[int(row['p']) for row in check])
            assert not b and c and [[str(x) for x in z] for z in rows]==[list(row.values()) for row in check]
        print('Even degrees checked',len(good),'other than Gold or Kasami:',sorted(set(mlist)-good))
if __name__=='__main__':main()
