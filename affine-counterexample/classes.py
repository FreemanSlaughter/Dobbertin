"""Compare the n=17 histograms under dihedral and affine transformations."""
from itertools import combinations
from collections import defaultdict
from math import prod
from sys import argv

if not __debug__:
    raise SystemExit("Run Python without -O")
n=17


def transform(S,a):
    return min(tuple(sorted((a*(i-j))%n for i in S)) for j in S)


def dihedral(S):
    return min(transform(S,1),transform(S,-1))


def affine(S):
    return min(transform(S,a) for a in range(1,n))


def sidon(S):
    return len({(i-j)%n for i in S for j in S if i!=j})==12


def gaussian(k,d):
    return prod(2**k-2**j for j in range(d))//prod(2**d-2**j for j in range(d))


sets=sorted({dihedral(S) for S in combinations(range(n),4)})
assert len(sets)==84
if argv[1:]==["list"]:
    for S in sets:
        print(*S[1:])
    raise SystemExit

classes=defaultdict(set)
profiles=defaultdict(set)
hist={}
with open("all.txt") as f:
    for line in f:
        a,b,c,*values=map(int,line.split())
        S=(0,a,b,c)
        assert S not in hist and len(values)==18
        assert min(values)>=0 and sum(values)==(2**17-1)**2
        hist[S]=tuple(values)
        # Include only dimensions >=5, where proper supports cannot contribute.
        classes[affine(S)].add(tuple(values[5:]))
        profiles[affine(S)].add(tuple(values))
assert sorted(hist)==sets and len(classes)==11
for S in sorted(classes):
    print(S,'Sidon' if sidon(S) else 'non-Sidon',
          len(profiles[S]),'different exact-support histograms,',
          len(classes[S]),'different tails from dimension 5')
    if sidon(S):
        assert len(profiles[S])==8
    else:
        assert len(profiles[S])==1
assert sum(sidon(S) for S in classes)==2
A=hist[0,2,5,13]
B=hist[0,1,3,7]
moments=[sum(gaussian(k,d)*(a-b) for k,(a,b) in enumerate(zip(A,B))) for d in range(7)]
print("Differences of normalized Gaussian moments",moments)
assert moments==[0,0,0,0,2108,816,17]
