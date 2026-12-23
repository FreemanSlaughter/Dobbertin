"""Compute the geometric group type from critical-point sums for odd 5 <= m <= 1023."""

def critical_polynomial(m):
    # Binary coefficient encoding for X^m + (X+1)^m in Y = X^2+X.
    a,b = 0,1
    for _ in range(1,m):
        a,b=b,b^(a<<1)
    return b

def odd_inertia(m):
    # Newton sums of the roots of G_m.
    # Test sum_y y^{1+m*i} for 0 <= i < deg(G_m).
    g=critical_polynomial(m)
    k=m//2
    assert g.bit_length()==k+1
    coeff=sum(((g>>(k-j))&1)<<(j-1) for j in range(1,k+1))
    mask=(1<<k)-1
    prev=0
    for j in range(1,2+(k-1)*m):
        value=((coeff&prev).bit_count()&1)
        if j<=k:
            value^=(j&1)&(g>>(k-j))
        if value and (j-1)%m==0:
            return True
        prev=((prev<<1)|value)&mask
    return False

if __name__=='__main__':
    groups={'GL':[],'A':[],'S':[]}
    for m in range(5,1024,2):
        kind='GL' if (m&(m+1))==0 else 'S' if odd_inertia(m) else 'A'
        groups[kind].append(m)
    for typ,elts in groups.items():
        print(typ,len(elts),elts if typ!='S' else '')
    assert groups['A']==[455]
