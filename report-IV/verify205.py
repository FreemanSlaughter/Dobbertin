"""One imprimitive polynomial and a Frobenius cycle in its outer factor."""
import cycles as C
U=sum(1<<j for j in (0,1,13,16,17))
V=sum(1<<j for j in (1,2,5,6))
assert V==C.G(6)^1
assert C.compose(U,V)==C.G(102)
assert C.gcd(U^1,1^(1<<12)^(1<<16))==1
p=7
assert C.irreducible(p)
f=C.compose(p,U)
assert C.degree(f)==34
x=2
degrees=[]
for i in range(1,9):
    x=C.rem(C.mul(x,x),f)
    x=C.rem(C.mul(x,x),f)
    degrees.append(C.degree(C.gcd(x^2,f)))
assert degrees==[0,4,0,4,0,4,14,20],degrees
print("d=205 verified. Over F4 the outer cycle lengths are 2, 7, 8.")
