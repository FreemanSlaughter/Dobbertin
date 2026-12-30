// Collision search at ordinary inputs and a second order of ratio probes.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++20 -march=native finish41.cpp -o finish41
// ./finish41 L.bin < unresolved.txt > collisions.csv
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
constexpr U P=164511353,R=13367,M=P*R,K=(P-1)/82,beta=17854950;
constexpr U limit=1u<<21;
void check(bool ok){if(!ok)std::abort();}
inline U mul(U a,U b){
    W z=W(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
    U hi=U(z>>41), v=(U(z)&M)^hi^(hi<<3);
    U t=v>>41;
    return (v&M)^t^(t<<3);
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
inline U product(U a,U b){
    W z=W(a)*b;
    U t=(U(z)&M)+U(z>>41);
    return t>=M?t-M:t;
}
U inv(U d){
    U a=d,b=1;
    for(U k=(P-1)*(R-1)-1;k;k>>=1,a=product(a,a))if(k&1)b=product(b,a);
    check(product(d,b)==1);
    return b;
}
std::set<U> known;
void insert(U d){
    U f=inv(d);
    for(I i=0;i<41;i++){
        known.insert(d);
        known.insert(f);
        d=(d<<1)%M;
        f=(f<<1)%M;
    }
}
void families(){
    for(I i=1;i<=20;i++){
        U x=1ull<<i;
        insert(x+1);
        insert(x*x-x+1);
    }
    insert((1u<<20)+3);
    insert((1u<<20)+(1u<<10)-1);
    insert(M-1);
    check(known.size()==3403);
}
// Choose coordinates so that Frobenius acts as cyclic rotation.
U normal[5][512];
void basis(){
    U col[41];
    for(U form=1;;++form){
        U pivot[41]={};
        I rank=0;
        for(I i=0;i<41;i++){
            U x=U(1)<<i,y=0;
            for(I j=0;j<41;j++,x=mul(x,x))
                y|=U(std::popcount(x&form)&1)<<j;
            col[i]=y;
            while(y){
                I p=std::countr_zero(y);
                if(pivot[p]==0){pivot[p]=y;rank++;break;}
                y^=pivot[p];
            }
        }
        if(rank==41)break;
    }
    for(I t=0;t<5;t++)for(I x=1;x<(t<4?512u:32u);x++)
        normal[t][x]=normal[t][x&(x-1)]^col[9*t+std::countr_zero(x)];
}
inline U transform(U x){
    return normal[0][x&511]^normal[1][(x>>9)&511]^normal[2][(x>>18)&511]
        ^normal[3][(x>>27)&511]^normal[4][x>>36];
}
// Invariant under cyclic shifts. A match still needs direct verification.
inline I key(U w){
    U x=transform(w);
    U y=x&((x>>3)|(x<<38));
    __m128i a=_mm_cvtsi64_si128(y);
    U z=__builtin_bswap64(_mm_cvtsi128_si64(
        _mm_gf2p8affine_epi64_epi8(a,_mm_set1_epi64x(0x8040201008040201ULL),0)))>>23;
    W u=W(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),_mm_cvtsi64_si128(z),0));
    return I(u^(u>>41));
}
U tables[3][16384];
void init(){
    families();basis();
    for(I j=0;j<3;j++){
        U step=power(2,1ull<<(14*j));
        tables[j][0]=1;
        for(I i=1;i<16384;i++)tables[j][i]=mul(tables[j][i-1],step);
    }
    for(U x=1;x<2048;x++)check(key(x)==key(mul(x,x)));
}
inline U exp2(U v){
    return mul(mul(tables[0][v&16383],tables[1][(v>>14)&16383]),tables[2][v>>28]);
}
U c[K],w[2*K];
struct Endpoint {U a,b;I t;};
std::vector<Endpoint> endpoint;
// Index the normalized residue of d modulo P.
struct RowIndex {
    static constexpr I bits=22,mask=(1u<<bits)-1;
    U keys[1u<<bits];
    I first(I a) const{return (a*0x9e3779b9u)>>(32-bits);}
    void put(I a,I i){
        I p=first(a);
        while(keys[p])p=(p+1)&mask;
        keys[p]=(U(i)<<32)|a;
    }
    I at(I a) const{
        for(I p=first(a);keys[p];p=(p+1)&mask)
            if(I(keys[p])==a)return keys[p]>>32;
        std::fprintf(stderr,"Residue %u does not belong to a normalized row.\n",a);
        std::exit(2);
    }
} row;
U rho[R];
void load(const char* file){
    auto f=std::fopen(file,"rb");
    check(f && std::fread(c,sizeof(U),K,f)==K && std::fgetc(f)==EOF);
    std::fclose(f);
    U a=1;
    for(U i=0;i<K;i++){
        check(c[i]<M);
        w[i]=exp2(R*a);
        w[K+i]=exp2(M-R*a);
        check((w[i]^1)==exp2(c[i]));
        row.put(a,i);
        a=a*beta%P;
    }
    check(a==P-1);row.put(P-1,K);
    for(U i=0;i<R;i++)rho[i]=exp2(P*i);
    endpoint.reserve(K);
    for(U i=0;i<K;i++)endpoint.push_back({w[K+i],exp2(M-c[i]),I(c[i]%R)});
}
U derivative(U x,U d){return power(x,d)^power(x^1,d);}
Pair check_hit(U x,U y,U d){
    U z=derivative(x,d),v=derivative(y,d);
    for(I j=0;j<41;j++,y=mul(y,y),v=mul(v,v))
        if(z==v&&(x^y)>1)return {x,y};
    return {};
}
Pair inverse_hit(Pair hit,U d){
    U z=power(derivative(hit[0],d),M-1);
    return {mul(z,power(hit[0],d)),mul(z,power(hit[1],d))};
}
constexpr I bits=19, size=1u<<bits, block=256;
I slots[size];
U tau[R];
// An independent search in a different order on the original ratios.
// Process 256 consecutive j's at a time, interleaving eight bands.
using Z=__m512i;
inline Z vz(U x){return _mm512_set1_epi64(x);}
inline Z reverse41(Z a){
    Z z=_mm512_gf2p8affine_epi64_epi8(a,vz(0x8040201008040201ULL),0);
    Z m=_mm512_set_epi64(0x08090a0b0c0d0e0fULL,0x0001020304050607ULL,
                         0x08090a0b0c0d0e0fULL,0x0001020304050607ULL,
                         0x08090a0b0c0d0e0fULL,0x0001020304050607ULL,
                         0x08090a0b0c0d0e0fULL,0x0001020304050607ULL);
    return _mm512_srli_epi64(_mm512_shuffle_epi8(z,m),23);
}
inline Z nonlinear(Z x){
    Z y=x&(_mm512_srli_epi64(x,3)|_mm512_slli_epi64(x,38));
    Z ry=reverse41(y);
    Z a=_mm512_clmulepi64_epi128(x,ry,0x00);
    Z b=_mm512_clmulepi64_epi128(x,ry,0x11);
    Z lo=_mm512_unpacklo_epi64(a,b),hi=_mm512_unpackhi_epi64(a,b);
    return lo^_mm512_shrdi_epi64(lo,hi,41);
}
alignas(64) U list[2*K];
void init_list(){
    U a=1;
    for(U i=0;i<K;i++,a=a*beta%P){
        list[i]=c[i];list[i+K]=(c[i]+M-R*a)%M;
    }
}
inline Z derivative_logs(U start,U k,Z d){
    Z x=_mm512_loadu_si512(list+start);
    Z y=_mm512_loadu_si512(list+start+k);
    Z lo=_mm512_madd52lo_epu64(vz(0),x,d), hi=_mm512_madd52hi_epu64(vz(0),x,d);
    // The exact product has 82 bits. Split at bit 41, then use
    // 2^41 = 1 modulo M to add the two halves.
    Z res=y+vz(2*M)-(lo&vz(M))-_mm512_shrdi_epi64(_mm512_slli_epi64(lo,12),hi,53);
    res=_mm512_min_epu64(res,res-vz(M));
    return _mm512_min_epu64(res,res-vz(M));
}
void test_logs(){
    alignas(64) U test[8];
    for(U j=0;j<64000;j+=8){
        U k=(j*123457)%K,d=c[j];
        _mm512_store_si512(test,derivative_logs(j,k,vz(d)));
        for(U i=0;i<8;i++)check(test[i]==(list[j+k+i]+M-product(c[j+i],d))%M);
    }
}
constexpr I altbits=18,altmask=(1u<<altbits)-1;
I altslots[1u<<altbits];
inline U log_at(U j,U k,U d){return (list[j+k]+M-product(c[j],d))%M;}
Pair ratio_scan(U d,U k,U& probes){
    constexpr I bands=8, strain=K/(block*bands)*block;
    Z vec=vz(d);
    std::fill_n(altslots,1u<<altbits,0u);
    for(I p=0;p<strain;p+=block)for(I h=0;h<bands;h++){
        I start=p+h*strain;
        alignas(64) I keys[block];
        #pragma GCC unroll 4
        for(I i=0;i<block;i+=8){
            Z logs=derivative_logs(start+i,k,vec);
            _mm256_store_si256((__m256i*)(keys+i),_mm512_cvtepi64_epi32(nonlinear(logs)));
        }
        probes+=block;
        for(I i=0;i<block;i++){
            I j=start+i;
            I pos=keys[i]&altmask;
            I tag=((keys[i]<<(21-altbits))^I(d<<21))&~(limit-1);
            I old=altslots[pos];
            altslots[pos]=j|tag;
            if(old&&((old^tag)>>21)==0){
                I t=old&(limit-1);
                U a=log_at(j,k,d), b=log_at(t,k,d);
                for(I s=0;s<41;s++){
                    if(a==b){
                        U X=exp2(M-list[j+K]);
                        U Y=exp2(M-list[t+K]);
                        for(I l=0;l<s;l++)Y=mul(Y,Y);
                        return {X,Y};
                    }
                    b=((b<<1)&M)|(b>>40);
                }
            }
        }
    }
    return {};
}

template<bool special>
Pair search(U d,U k,U& probes){
    std::fill_n(slots,size,0u);
    if(special){
        check((d+1)%P==0);
        U a=(d+1)/P;
        for(I i=0;i<R;i++)tau[i]=rho[i*a%R];
    }
    for(I start=0;start<K;start+=block){
        I n=std::min(U(block),K-start);
        I keys[block];
        for(I i=0;i<n;i++){
            I j=start+i;
            U y;
            if(special){
                auto x=endpoint[j];
                y=x.a^mul(x.b,tau[x.t]);
            }else y=w[j+k]^exp2(product(c[j],d));
            keys[i]=key(y);
        }
        probes+=n;
        for(I i=0;i<n;i++){
            I j=start+i;
            I pos=keys[i]&(size-1);
            I tag=((keys[i]<<(21-bits))^I(d<<21))&~(limit-1);
            I old=slots[pos];
            slots[pos]=j|tag;
            if(((old^tag)>>21)==0){
                I t=old&(limit-1);
                if(t<j){
                    auto hit=check_hit(w[j],w[t],d);
                    if(hit[0])return hit;
                }
            }
        }
    }
    return {};
}
}
int main(int argc,char**argv){
    check(argc==2);
    init();load(argv[1]);init_list();test_logs();
    std::unordered_map<U,Pair> saved;
    U ratio=0;
    U d,known_count=0,failed=0,hits=0,probes=0;
    while(std::scanf("%" SCNu64,&d)==1){
        check(d>0&&d<M&&std::gcd(d,M)==1);
        if(known.contains(d)){++known_count;continue;}
        Pair p{};
        if(d%P==1)p={330726179984,0};
        else if(saved.contains(d))p=saved.at(d);
        else{
            U k=row.at(d%P);
            if(k!=K)p=ratio_scan(d,k,ratio);
            if(!p[0])p=k==K?search<true>(d,k,probes):search<false>(d,k,probes);
            if(!p[0]){
                std::fprintf(stderr,"unresolved %" PRIu64 "\n",d);
                ++failed;
                continue;
            }
            if(k==K)saved[inv(d)]=inverse_hit(p,d);
        }
        check((p[0]^p[1])>1 && derivative(p[0],d)==derivative(p[1],d));
        ++hits;
        std::printf("%" PRIu64 ",%" PRIu64 ",%" PRIu64 "\n",d,p[0],p[1]);
    }
    std::fprintf(stderr,"collisions %" PRIu64 " standard %" PRIu64 " failures %" PRIu64
                 " probes %" PRIu64 "\n",hits,known_count,failed,probes);
    std::fprintf(stderr,"ratio probes %" PRIu64 "\n",ratio);
    return failed||!std::feof(stdin)||std::fflush(stdout);
}
