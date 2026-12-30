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
constexpr int n=37;
constexpr U q=U(1)<<n, M=q-1, N=q+1;
inline void check(bool b){if(!b)abort();}
inline U cl(U a,U b){
    return _mm_cvtsi128_si64(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
}
// Modulo X^37+X^5+X^4+X^3+X^2+X+1.
inline U mul(U a,U b){
    V z=(V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
    U v=(U(z)&M)^cl(U(z>>n),63);
    return (v&M)^cl(v>>n,63);
}
inline U power(U x,U e){
    U v=1;
    for(;e;e>>=1,x=mul(x,x))if(e&1)v=mul(v,x);
    return v;
}
inline void field_test(){
    check(power(2,M)==1);
    for(U f:{223,616318177})check(power(2,M/f)!=1);
}
// Frobenius-equivariant and invertible binary change of coordinates.
struct Normal {
    U tab[5][256]{};
    Normal(){
        U lin[40]{};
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
        for(I i=0;i<5;i++)for(I j=1;j<256;j++)
            tab[i][j]=tab[i][j&(j-1)]^lin[i*8+countr_zero(j)];
    }
    U operator()(U v) const {return tab[0][v&255]^tab[1][(v>>8)&255]^tab[2][(v>>16)&255]^tab[3][(v>>24)&255]^tab[4][v>>32];}
};
