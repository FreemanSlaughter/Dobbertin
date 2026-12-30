"""Mutation tests for the two-row subgroup stream.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
from pathlib import Path
from struct import pack
from subprocess import run
from sys import argv
from tempfile import TemporaryDirectory

checker,logs,stream=argv[1:]
with Path(stream).open("rb") as f:
    data=f.read(2*234*8)
assert len(data)==3744 and data[:1872]==bytes(1872)
with TemporaryDirectory() as tmp:
    path=Path(tmp)/"rows.bin"
    def check(blob,why):
        path.write_bytes(blob)
        result=run([checker,logs,"0","2",path],capture_output=True)
        if why is None:
            assert result.returncode==0 and len(result.stdout.splitlines())>=234
        else:
            assert result.returncode and why in result.stderr, result.stderr
    check(data,None)
    check(data[:-1],b"short witness file")
    check(data+b"x",b"extra data")
    check(pack("<Q",1<<48)+data[8:],b"input range")
    check(pack("<Q",1)+data[8:],b"false collision")
print("valid and corrupted subgroup samples passed")
