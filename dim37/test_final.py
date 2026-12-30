"""Success and rejection tests for the direct collision checker.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import sys
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory

checker = sys.argv[1] if len(sys.argv)>1 else "./final37"
hits = [
    b"32664863380,137198432632,54294055589\n",
    b"113402544567,46827291974,44986581900\n",
    b"56701272283,20200539290,130125099850\n",
]
with TemporaryDirectory() as tmp:
    path=Path(tmp)
    def check(ds, records, expected):
        (path/"left").write_bytes(ds)
        (path/"rows").write_bytes(records)
        p=run([checker,path/"left",path/"rows"],capture_output=True)
        if expected is None:assert p.returncode and not p.stdout,(p,ds,records)
        else:assert p.returncode==0 and p.stdout==expected,(p,ds,records)
    ds=b"3\n32664863380\n113402544567\n5\n56701272283\n9\n"
    records=b"".join(hits)
    check(ds,records,b"3\n5\n9\n")
    check(ds[:-1],records[:-1],b"3\n5\n9\n")
    check(ds,b"",ds)
    check(ds+ds,records,None)
    check(ds,records+hits[0],None)
    check(ds,records+hits[2],None)
    check(ds,b"".join(reversed(hits)),None)
    for junk in [b" ",b"\0",b"\n",b"-1",b"1,2,3,4",b"20000000000000000000000"]:
        check(ds,records+junk,None)
        check(ds+junk,records,None)
    check(ds,records[:-1]+b"\x00",None)
    check(ds,b"3,0,2\n",None)
    check(ds,b"3,2,3\n",None)
    check(ds,b"3,0,137438953472\n",None)
    check(ds,b"99,1,5\n",None)
    check(b"3\n1\n5\n",b"1,0,2\n",b"3\n5\n")
print('valid samples and malformed input tests passed')
