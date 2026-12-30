"""Enumerate both endpoint rows in dimension 41.
Freeman Slaughter, University of South Florida, fslaughter@usf.edu
"""
P, R=164511353,13367
for e in (1,P-1):
    for s in range(1,R):
        print(e+P*((s-e)*pow(P,-1,R)%R))
