"""Tiny acceptance and rejection tests for the degree-41 verifier.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
import struct
import sys
from mmap import mmap, ACCESS_READ
from subprocess import run

exe, file = sys.argv[1:]
h, r = 164511353, 13367
M, K = h*r, (h-1)//82
beta = pow(3,41,h)


def field_mul(a,b):
    x=0
    while b:
        bit=b&-b
        x ^= a<<(bit.bit_length()-1)
        b-=bit
    while x.bit_length()>41:
        x ^= ((1<<41)+9)<<(x.bit_length()-42)
    return x


def power(x,d):
    a=1
    for b in bin(d)[2:]:
        a=field_mul(a,a)
        if b=='1':
            a=field_mul(a,x)
    return a


def derivative(j,d):
    a=power(2,r*pow(beta,j,h))
    x=field_mul(a,power(a^1,M-1))
    return power(x,d)^power(x^1,d)


def test(row,data):
    def coord(j):
        x=struct.unpack_from('<Q',data,8*(j%K))[0]
        return x if j<K else (x-r*pow(beta,j-K,h))%M

    def exponent(s):
        return e+h*(((s-e)*pow(h,-1,r))%r)
    e=pow(beta,row,h)
    hits={}
    keys={}
    for j in range(8500):
        x,y=coord(j),coord(j+row)
        z=(y-e*x)%h
        orbit=[(z<<i)%h for i in range(41)]
        key=min(orbit)
        b=orbit.index(key)
        if key in keys:
            t,u,v,a=keys[key]
            k=(a-b)%41
            if (x-(u<<k))%r:
                s=((y-(v<<k))*pow(x-(u<<k),-1,r))%r
                if s and s not in hits:
                    d=exponent(s)
                    assert derivative(j,d)==power(derivative(t,d),1<<k)
                    hits[s]=j|(t<<24)|(k<<48)
        keys[key]=j,x,y,b
    assert hits
    binary=b''.join(struct.pack('<Q',hits.get(s,0)) for s in range(1,r))
    expected=''.join(str(exponent(s))+'\n' for s in range(1,r) if s not in hits).encode()
    def check(blob,success):
        p=run([exe,file,str(row),str(row+1)],input=blob,capture_output=True)
        if success:
            assert not p.returncode and p.stdout==expected, p.stderr
        else:
            assert p.returncode
    check(binary,True)
    if row==1:
        check(binary+b'\0',False)
        check(binary[1:],False)
        check(struct.pack('<Q',41<<48)+binary[8:],False)
        check(struct.pack('<Q',111|(111<<24))+binary[8:],False)
        check(struct.pack('<Q',K)+binary[8:],False)
    print(row,len(hits),'verified witnesses')


with open(file, 'rb') as f, mmap(f.fileno(),0,access=ACCESS_READ) as mm:
    test(1,mm)
    test(K-1,mm)
