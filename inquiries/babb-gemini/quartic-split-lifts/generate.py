#!/usr/bin/env python3
"""Compute base-degree cutoffs by repeated doubling."""
print('index,base_degree')
q = 1
m = 0
for p in range(3,257):
    while 2*q<=3*12**(4*p):
        m += 1
        q += q
    print(f'{p},{m}')
