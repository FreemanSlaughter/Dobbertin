// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using U=uint64_t;
using V=__uint128_t;
using I=uint32_t;
constexpr int n=33;
constexpr U q=U(1)<<n, M=q-1, N=q+1;
inline void check(bool b){if(!b)abort();}
inline U cl(U a,U b){
    return _mm_cvtsi128_si64(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
}
// Modulo X^33+X^6+X^4+X+1.
inline U mul(U a,U b){
    V z=(V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
    U v=(U(z)&M)^cl(U(z>>n),83);
    return (v&M)^cl(v>>n,83);
}
inline U power(U x,U e){
    U v=1;
    for(;e;e>>=1,x=mul(x,x))if(e&1)v=mul(v,x);
    return v;
}
inline void field_test(){
    check(power(2,M)==1);
    for(U f:{7,23,89,599479})check(power(2,M/f)!=1);
}
inline U rot(U d){
    U x=d;
    for(int i=1;i<n;i++){x=2*x%M;d=min(d,x);}
    return d;
}
inline U prod(U a,U b){return V(a)*b%M;}
inline U inverse(U d){
    U e=1;
    for(U a=d,j=U(6)*22*88*599478-1;j;j>>=1,a=prod(a,a))if(j&1)e=prod(e,a);
    check(prod(e,d)==1);
    return e;
}
inline set<U> standard33(){
    set<U> S;
    auto add=[&](U d){S.insert(rot(d));S.insert(rot(inverse(d)));};
    for(int j=1;j<n;j++)if(gcd(j,n)==1){
        U b=U(1)<<j;
        add(b+1);
        add((prod(b,b)+M+1-b)%M);
    }
    add(65536+3);add(65536+256-1);add(M-1);
    check(S.size()==43);
    return S;
}
// Frobenius-equivariant and invertible binary change of coordinates.
struct Normal {
    U tab[3][2048]{};
    Normal(){
        U lin[n];
        for(U f=1;;f++){
            U pivot[n]{};
            int rank=0;
            for(int i=0;i<n;i++){
                U x=U(1)<<i,v=0;
                for(int j=0;j<n;j++){
                    v|=U(popcount(x&f)&1)<<j;
                    x=mul(x,x);
                }
                lin[i]=v;
                while(v){
                    auto p=countr_zero(v);
                    if(pivot[p])v^=pivot[p];
                    else{pivot[p]=v;rank++;break;}
                }
            }
            if(rank==n)break;
        }
        for(I i=0;i<3;i++)for(I j=1;j<2048;j++)
            tab[i][j]=tab[i][j&(j-1)]^lin[i*11+countr_zero(j)];
    }
    U operator()(U v) const {return tab[0][v&2047]^tab[1][(v>>11)&2047]^tab[2][v>>22];}
};
