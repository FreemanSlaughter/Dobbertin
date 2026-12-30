// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include <algorithm>
#include <array>
#include <bit>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <numeric>
#include <set>
#include <unordered_map>
#include <vector>

namespace {
using U=std::uint64_t;
using I=std::uint32_t;
using W=__uint128_t;
using Pair=std::array<U,2>;
constexpr U M=(1ull<<43)-1;
inline W cl(U a,U b){return (W)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);}
inline U mul(U a,U b){
    W z=cl(a,b);
    U y=(U(z)&M)^U(cl(U(z>>43),89));
    return (y&M)^U(cl(y>>43,89));
}
U power(U a,U d){
    U b=1;
    while(d){
        if(d&1)b=mul(b,a);
        d>>=1;
        a=mul(a,a);
    }
    return b;
}
// Choose coordinates so that Frobenius acts as cyclic rotation.
U normal[5][512];
void basis(){
    U col[43];
    for(U form=1;;++form){
        U pivot[43]={};
        I rank=0;
        for(I i=0;i<43;i++){
            U x=U(1)<<i,y=0;
            for(I j=0;j<43;j++,x=mul(x,x))
                y|=U(std::popcount(x&form)&1)<<j;
            col[i]=y;
            while(y){
                I p=std::countr_zero(y);
                if(pivot[p]==0){pivot[p]=y;rank++;break;}
                y^=pivot[p];
            }
        }
        if(rank==43)break;
    }
    for(I t=0;t<5;t++)for(I x=1;x<(t<4?512u:128u);x++)
        normal[t][x]=normal[t][x&(x-1)]^col[9*t+std::countr_zero(x)];
}
inline U transform(U x){
    return normal[0][x&511]^normal[1][(x>>9)&511]^normal[2][(x>>18)&511]
        ^normal[3][(x>>27)&511]^normal[4][x>>36];
}
// Invariant under cyclic shifts. A match still needs direct verification.
U derivative(U x,U d){return power(x,d)^power(x^1,d);}
U key(U y){
    U z=transform(y),r=z;
    for(int i=1;i<43;i++){z=(z>>1)|((z&1)<<42);r=std::min(r,z);}
    return r;
}
bool search(U d){
    std::vector<Pair> slots(1<<21);
    for(U x=0;x<(1ull<<26);x+=2){
        U y=derivative(x,d);
        U k=key(y);
        auto &s=slots[(k*0x9e3779b97f4a7c15ull)>>(64-21)];
        if(k==s[0]||y<2){
            U w=k==s[0]?s[1]:x;
            for(int j=0;j<43;j++,w=mul(w,w))
                if((w^x)>1&&derivative(w,d)==y){
                    printf("%lu,%lu,%lu\n",d,x,w);fflush(stdout);return true;
                }
        }
        s={k,x};
    }
    return false;
}
}
int main(){
    basis();U d;
    while(scanf("%lu",&d)==1)if(!search(d))return 1;
    return 0;
}
