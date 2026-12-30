// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include "common.hpp"
#include <bit>
#include <algorithm>
#include <vector>
using Z=__m512i;
inline Z rev31(Z x){
    Z y=_mm512_gf2p8affine_epi64_epi8(x,_mm512_set1_epi64(0x8040201008040201ULL),0);
    Z idx=_mm512_set_epi64(0x0c0d0e0f08090a0bULL,0x0405060700010203ULL,0x0c0d0e0f08090a0bULL,0x0405060700010203ULL,0x0c0d0e0f08090a0bULL,0x0405060700010203ULL,0x0c0d0e0f08090a0bULL,0x0405060700010203ULL);
    return _mm512_srli_epi32(_mm512_shuffle_epi8(y,idx),1);
}
inline Z set(U x){return _mm512_set1_epi64(x);}
inline Z add(Z x,Z y){return _mm512_add_epi64(x,y);}
inline Z mul(Z x,Z y){return _mm512_mul_epu32(x,y);}
inline Z fold(Z x){return add(_mm512_and_si512(x,set(M)),_mm512_srli_epi64(x,31));}
inline Z sub(Z x,Z y){return _mm512_sub_epi64(x,y);}
inline Z norm(Z x){return _mm512_min_epu32(x,sub(x,set(M)));}
inline Z load8(const I*p){return _mm512_cvtepu32_epi64(_mm256_loadu_si256((const __m256i*)p));}
// Invariant under rotating the 31 low bits.
inline Z hashkey(Z x){
    return norm(fold(mul(x,rev31(x))));
}
template<int L> inline void pass(const I* a,const I *b,U *out,I count,I d,I from){
    Z D=set(d);Z indexes=_mm512_slli_epi64(add(_mm512_set_epi64(7,6,5,4,3,2,1,0),set(from)),32);
    for(I j=0;j<count;j+=8*L){
        Z v[L];
        #pragma GCC unroll 8
        for(int i=0;i<L;i++)v[i]=norm(fold(add(mul(load8(a+j+8*i),D),sub(set(M),load8(b+j+8*i)))));
        #pragma GCC unroll 8
        for(int i=0;i<L;i++)v[i]=hashkey(v[i]);
        #pragma GCC unroll 8
        for(int i=0;i<L;i++){
            _mm512_storeu_si512(out+j+8*i,_mm512_or_si512(v[i],indexes));
            indexes=add(indexes,set(8ull<<32));
        }
    }
}
constexpr I B=15,L=4;
constexpr I buckets=1<<B,block=512,span=65536,low=span-1;
constexpr I batch=65536;
void search(const I *a,I end){
    static U slot[buckets];
    static U records[batch];
    alignas(64) U keys[block];
    U steps=0,hits=0,miss=0;
    double start=seconds();
    I d=1;
    for(I k=0;k<end;k++,d=product(d,g)){
        U record=0;
        for(I from=0;from<span;from+=block){
            pass<L>(a+from,a+from+k,keys,block,d,from);
            steps+=block;
            #pragma GCC unroll 4
            for(I i=0;i<block;++i){
                U z=keys[i];
                I bucket=z&(buckets-1);
                U old=slot[bucket];slot[bucket]=z;
                if(__builtin_expect(I(z)==I(old),0)){
                    I j=z>>32,t=old>>32;
                    hits++;
                    if(t>=j)continue;
                    U x=(U(d)*a[j]+M-a[j+k])%M,y=(U(d)*a[t]+M-a[t+k])%M;
                    y|=y<<31;
                    for(I b=0;b<31;++b)if(((y>>b)&M)==x){
                        record=U(j)|(U(t)<<16)|(U((31-b)%31)<<32);
                        goto found;
                    }
                }
            }
        }
        miss++;
        found:
        records[k%batch]=record;
        if((k+1)%batch==0 || k+1==end){
            I count=1+k%batch;
            check(fwrite(records,sizeof(U),count,stdout)==count && !fflush(stdout));
            if(((k+1)%(batch*8))==0 || k+1==end || k+1==batch){
                double dur=seconds()-start;
                fprintf(stderr,"rows=%u probes=%.1f hits=%.2f unresolved=%lu rate=%.1fM/s cpu=%.1f projection=%.1fs\n",
                        k+1,1.*steps/(k+1),1.*hits/(k+1),miss,steps/dur/1e6,dur,dur*(K+1)/(k+1));
            }
        }
    }
}
int main(int argc,char**argv){
    check(argc==2||argc==3);
    I end=argc==3?atoi(argv[2]):K+1;
    check(end>0 && end<=K+1);
    std::vector<I> a(K+span);
    auto f=fopen(argv[1],"rb");
    check(f&&fread(a.data(),sizeof(I),K,f)==K&&fgetc(f)==EOF&&!ferror(f));
    fclose(f);
    for(I j=0,i=1;j<span;++j,i=product(i,g))a[K+j]=(a[j]+M-i)%M;
    search(a.data(),end);
}
