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
constexpr int n=39;
constexpr U q=U(1)<<n, M=q-1, N=q+1;
inline void check(bool b){if(!b)abort();}
// Modulo X^39+X^4+1.
inline V cl(U a,U b){
    return (V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
}
inline U fold(V z){
    U t=z>>n;
    U x=(U(z)&M)^t^(t<<4);
    t=x>>n;
    return (x&M)^t^(t<<4);
}
inline U mul(U a,U b){return fold(cl(a,b));}
inline U power(U x,U e){
    U v=1;
    for(;e;e>>=1,x=mul(x,x))if(e&1)v=mul(v,x);
    return v;
}
inline void field_test(){
    check(power(2,M)==1);
    for(U f:{7,79,8191,121369})check(power(2,M/f)!=1);
}
