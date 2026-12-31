from one import *
M=triple(1,2)
for j,w in words(15):
 if j not in (2401,385,1027,1537):continue
 A=prod(M,w,2,mod=4)
 print(j,w,len(A),flush=True)
 V=[A]
 for i in range(220):
    B=prod(M,'20',2,A,mod=4)
    if B in V:
        print(j,'period',V.index(B),len(V)-V.index(B),flush=True)
        break
    V.append(B)
    A=B
