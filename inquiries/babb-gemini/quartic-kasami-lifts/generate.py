#!/usr/bin/env python3
"""Output the base degree thresholds from the projection bound."""
print('index,base_degree')
value,m = 3,1
for p in range(1,257):
    value *= 56**4
    while (2<<m)<=value:
        m += 1
    if p>=2:
        print(f'{p},{m}')
