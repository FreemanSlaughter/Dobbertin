// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <ctime>
#include <immintrin.h>
using I=uint32_t; using U=uint64_t;
constexpr I M=2147483647,K=34636833,g=1143995257;
inline void check(bool x){if(!x){fprintf(stderr,"check failed\n");abort();}}
inline I product(U a,U b){return a*b%M;}
inline I power(I a,I n){I y=1;for(;n;n>>=1,a=product(a,a))if(n&1)y=product(y,a);return y;}
inline double seconds(){return double(clock())/CLOCKS_PER_SEC;}
inline I timesX(I x){return ((x<<1)&M)^((x>>30)*9u);}
inline I field(I a,I b){
    U z=_mm_cvtsi128_si64(_mm_clmulepi64_si128(_mm_cvtsi32_si128(a),_mm_cvtsi32_si128(b),0));
    U t=z>>31;
    z=(z&M)^t^(t<<3);
    t=z>>31;
    return (z&M)^t^(t<<3);
}
struct Table{
    static constexpr I width=1<<15;
    I small[width],large[width*2];
    Table(){
        small[0]=large[0]=1;
        for(I i=1;i<width;i++)small[i]=timesX(small[i-1]);
        I t=timesX(small[width-1]);
        for(I j=1;j<2*width;j++)large[j]=field(large[j-1],t);
        check(value(M)==1);
    }
    inline I value(I j)const{return field(small[j&(width-1)],large[j>>15]);}
};
