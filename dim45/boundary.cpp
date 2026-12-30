// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Exhaust the cubic trace test on the two exceptional non-APN powers.
#include <array>
#include <vector>
#include <unordered_map>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
using U=uint64_t;using V=__uint128_t;
constexpr U M=(U(1)<<45)-1,m=32767,N=M/m;
inline V cl(U a,U b){return (V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);}
inline U mul(U a,U b){
    V z=cl(a,b);
    U y=(U(z)&M)^U(cl(U(z>>45),27));
    return (y&M)^U(cl(y>>45,27));
}
U power(U a,U e){U b=1;for(;e;e>>=1,a=mul(a,a))if(e&1)b=mul(a,b);return b;}
void check(bool ok){if(!ok)std::abort();}
using Triple=std::array<U,3>;
using Test=std::array<Triple,3>;
Test generate(U x){
    Test res;
    res[0][0]=x;
    res[1][0]=power(x,33025);
    res[2][0]=power(x,1610579967);
    for(auto &a:res){a[1]=power(a[0],32768);a[2]=power(a[1],32768);}
    return res;
}
U component(U p){
    U x=N/p;
    while(x%p!=1)x+=N/p;
    check(x<N);
    return power(2,x*m);
}
inline U Tr(const Triple &x,const Triple &y){
    return mul(x[0],y[0])^mul(x[1],y[1])^mul(x[2],y[2]);
}
int main(){
    check(power(2,M)==1);
    for(U p:{7,31,73,151,631,23311})check(power(2,M/p)!=1);
    std::unordered_map<U,std::array<U,2>> want;
    U g=power(2,N),x=1;
    want[0]={0,0};
    for(U i=0;i<m;i++){
        want[x]={power(x,33025),power(x,1610579967)};
        x=mul(x,g);
    }
    check(want.size()==m+1);
    U a=component(73),b=component(631),c=component(23311);
    std::vector<Test> B;
    x=1;
    for(int j=0;j<23311;j++){B.push_back(generate(x));x=mul(x,c);}
    U total=0,encoded=0,counts[2]={};
    U r=1;
    for(int i=0;i<=14;i++){
        U y=power(b,i==0?0:r);
        for(int u=0;u<73;u++){
            auto A=generate(y);
            for(int j=0;j<23311;j++){
                if(!i&&!u&&!j)continue;
                encoded++;
                total+=i?45:1;
                U w=Tr(A[0],B[j][0]);
                const auto &v=want.at(w);
                for(int z=0;z<2;z++)if(v[z]==Tr(A[z+1],B[j][z+1])){
                    if(!counts[z])printf("first %d %d %d %d\n",z,i,u,j);
                    counts[z]+=i?45:1;
                }
            }
            y=mul(y,a);
        }
        if(i)r=r*362%631;
    }
    check(total==N-1);
    printf("encoded=%lu projective=%lu hits_33025=%lu hits_1610579967=%lu\n",encoded,total,counts[0],counts[1]);
}
