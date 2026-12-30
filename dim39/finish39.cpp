// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Find ordinary derivative collisions outside the subgroup sieve.
#include <algorithm>
#include <array>
#include <bit>
#include <cinttypes>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <numeric>
#include <set>
#include <vector>
namespace {
using U=std::uint64_t;
using V=__uint128_t;
constexpr unsigned N=39;
constexpr U M=(U(1)<<N)-1;
inline U mul(U a,U b){
    V z=V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
    U hi=U(z>>N),t=(U(z)&M)^hi^(hi<<4);
    return (t&M)^(t>>N)^((t>>N)<<4);
}
U power(U a,U e){
    U z=1;
    for(;e;e>>=1,a=mul(a,a))if(e&1)z=mul(z,a);
    return z;
}
U rotate(U x,unsigned b){return ((x<<b)&M)|(x>>(N-b));}
U canon(U v){
    U ans=v;
    for(unsigned t=1;t<N;t++)ans=std::min(ans,rotate(v,t));
    return ans;
}
std::set<U> standard;
void insert(U d){
    U inv=1;
    for(U e=U(6)*78*8190*121368-1,a=d;e;e>>=1,a=V(a)*a%M)
        if(e&1)inv=V(inv)*a%M;
    if(V(d)*inv%M!=1)std::abort();
    standard.insert(canon(d));
    standard.insert(canon(inv));
}
void families(){
    for(unsigned j=1;j<N;j++)if(std::gcd(j,N)==1){
        U x=U(1)<<j;
        insert(1+x);
        insert((V(x)*x+1-x)%M);
    }
    insert(M-1);
    insert((1<<19)+3);
    insert((1<<19)+(1<<29)-1);
    if(standard.size()!=51)std::abort();
}
U transform[3][8192];
unsigned shift[79];
void setup(){
    // Squaring rotates the coordinates of the invertible map
    // z -> (ell(z),ell(z^2),...,ell(z^(2^38))).
    U col[N];
    for(U form=1;;form++){
        U pivot[N]={};
        unsigned rank=0;
        for(unsigned i=0;i<N;i++){
            U x=U(1)<<i,y=0;
            for(unsigned j=0;j<N;j++,x=mul(x,x))
                y|=U(std::popcount(x&form)&1)<<j;
            col[i]=y;
            while(y){
                auto p=std::countr_zero(y);
                if(pivot[p])y^=pivot[p];
                else {pivot[p]=y;rank++;break;}
            }
        }
        if(rank==N)break;
    }
    for(unsigned t=0;t<3;t++)for(unsigned v=1;v<8192;v++)
        transform[t][v]=transform[t][v&(v-1)]^col[13*t+std::countr_zero(v)];
    for(unsigned s=1;s<79;s++){
        unsigned best=s;
        for(unsigned i=1,v=s;i<N;i++){
            v=2*v%79;
            if(v<best){best=v;shift[s]=i;}
        }
    }
}
inline U key(U x){
    U y=transform[0][x&8191]^transform[1][(x>>13)&8191]^transform[2][x>>26];
    return y%79?rotate(y,shift[y%79]):canon(y);
}
constexpr unsigned bits=20,count=1<<bits;
std::vector<U> slots(count);
bool search(U d){
    std::fill(slots.begin(),slots.end(),0);
    U f=power(2,d),x=2,xd=f;
    for(unsigned i=1;i<count;i++,x=mul(x,2),xd=mul(xd,f)){
        U dx=xd^power(x^1,d),v=key(dx);
        U &w=slots[(v*0x9e3779b97f4a7c15ULL)>>(64-bits)];
        if(w&&(w>>bits)==v){
            U y=power(2,w&(count-1));
            U dy=power(y,d)^power(y^1,d);
            for(unsigned j=0;j<N;j++,y=mul(y,y),dy=mul(dy,dy)){
                if((x^y)>1&&dx==dy){
                    std::printf("%" PRIu64 ",%" PRIu64 ",%" PRIu64 "\n",d,x,y);
                    return true;
                }
            }
        }
        w=(v<<bits)|i;
    }
    return false;
}
}
int main(){
    families();
    setup();
    unsigned hits=0,known=0,miss=0;
    U d;
    while(std::scanf("%" SCNu64,&d)==1){
        if(standard.contains(canon(d)))known++;
        else if(search(d))hits++;
        else {std::fprintf(stderr,"unresolved %" PRIu64 "\n",d);miss++;}
    }
    std::fprintf(stderr,"collisions %u standard %u failures %u\n",hits,known,miss);
    return miss||!std::feof(stdin)||std::fflush(stdout);
}
