// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Subgroup derivative collisions on F_(2^41).
#include <cstdint>
#include <algorithm>
#include <array>
#include <immintrin.h>
#include <cstring>
#include <thread>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
#include <sys/mman.h>
using U=uint64_t;
using I=uint32_t;
constexpr I P=164511353,R=13367,K=2006236,g=17854950;
constexpr U M=U(P)*R;
void check(bool c){if(!c)abort();}
using Row=std::array<U,R-1>;
I A[2*K],e[K+1],inv[R];
uint8_t ph[R+9];
uint16_t B[2*K];
void init(const char *file){
    std::vector<U>L(K);
    auto f=fopen(file,"rb");
    check(f&&fread(L.data(),8,K,f)==K&&fgetc(f)==EOF);
    fclose(f);
    e[0]=1;
    for(I j=0;j<K;j++){
        U z=U(e[j])*R%P;
        A[j]=A[K+j]=(L[j]+P-((z+(z&1)*P)>>1))%P;
        B[j]=B[K+j]=L[j]%R;
        e[j+1]=U(e[j])*g%P;
    }
    check(e[K]==P-1);
    for(I i=1;i<R;i++){
        inv[i]= i==1?1:R-(R/i)*inv[R%i]%R;
    }
    for(I i=1;i<R;i++)if(!ph[i]){
        I y=i;
        for(I a=0;a<41;a++) {ph[y]=a?41-a:41;y=2*y%R;}
    }
    for(I i=1;i<R;i++)if(ph[i]==41)ph[i]=0;
}
constexpr I BITS=19;
constexpr I posbits=21,span=2002944,mask=(1u<<posbits)-1;
constexpr I buckets=1<<BITS,block=1024;
using Z=__m512i;
constexpr U rinv(){
    U t=1;for(int i=0;i<6;i++)t*=2-U(R)*t;
    return t;
}
static_assert(rinv()*R==1);
inline Z vz(U a){return _mm512_set1_epi64(a);}
inline Z add(Z x,Z y){return _mm512_add_epi64(x,y);}
inline Z sub(Z x,Z y){return _mm512_sub_epi64(x,y);}
inline Z mul(Z x,Z y){return _mm512_mul_epu32(x,y);}
inline Z loadv(const I *a){return _mm512_cvtepu32_epi64(_mm256_loadu_si256((const __m256i*)a));}
inline Z loadb(const uint16_t *a){return _mm512_cvtepu16_epi64(_mm_loadu_si128((const __m128i*)a));}
inline Z correct(Z a){return _mm512_min_epu32(a,sub(a,vz(P)));}
constexpr I tagbits=28-BITS, tbits=64-tagbits;
static_assert(tbits==55 && span<=K && span%2048==0);
struct Search{
    U *slot=(U*)mmap(nullptr,buckets*8,PROT_READ|PROT_WRITE,MAP_PRIVATE|MAP_ANONYMOUS,-1,0);
    Search(){check(slot!=MAP_FAILED);madvise(slot,buckets*8,MADV_HUGEPAGE);}
    ~Search(){munmap(slot,buckets*8);}
    I left,k,d;
    U pos=0,actual=0;
    alignas(64) I keys[block];
    alignas(64) U data[block];
    alignas(64) U old[block],cur[block];
    inline void prep(I start) {
        Z a=vz(d),u=vz((U(d)<<32)/P);
        #pragma GCC unroll 4
        for(I i=0;i<block;i+=8){
            I j=start+i;
            Z t=loadv(A+j),v=loadv(A+j+k);
            Z q=_mm512_srli_epi64(mul(t,u),32);
            Z r=sub(add(v,add(vz(2*P),mul(q,vz(P)))),mul(a,t));
            Z x=mul(correct(correct(r)),vz(R));
            // Equivariant phase from Y mod R, using Montgomery reduction.
            Z y=x&(_mm512_srli_epi64(x,3)|_mm512_slli_epi64(x,38));
            Z lo=_mm512_madd52lo_epu64(vz(0),y,vz(-rinv()));
            Z rem=_mm512_madd52hi_epu64(vz(1),lo,vz(R));
            Z angle=_mm512_i64gather_epi64(rem,ph,1)&vz(63);
            Z norm=(_mm512_sllv_epi64(x,angle)&vz(M))|_mm512_srlv_epi64(x,sub(vz(41),angle));
            Z h=mul(norm,vz(I(rinv()*0x9e3779b9)))&vz((1<<28)-1);
            Z z=add(vz(j+1),_mm512_set_epi64(7,6,5,4,3,2,1,0));
            Z c=loadb(B+j),e=loadb(B+j+k);
            // Pack j+1, phase, two B values, and the high nine bits of h.
            Z w=z|_mm512_slli_epi64(angle,21)|_mm512_slli_epi64(c,27)|_mm512_slli_epi64(e,41)|_mm512_slli_epi64(h&vz(~U(buckets-1)),36);
            _mm512_store_si512(data+i,w);
            _mm256_store_si256((__m256i*)(keys+i),_mm512_cvtepi64_epi32(h&vz(buckets-1)));
        }
    }
    // Same reduced rotation, solve the remaining linear congruence mod R.
    inline void match(U v,U w,Row &row){
        I b=(((w>>21)&63)+41-((v>>21)&63))%41;
        I r=(((v>>27)&16383)+R-((((w>>27)&16383)<<b)%R))%R;
        I s=(((v>>41)&16383)+R-((((w>>41)&16383)<<b)%R))%R;
        U z=((v&mask)-1)|(((w&mask)-1)<<24)|(U(b)<<48);
        if(!r){
            if(!s){row.fill(z);left=0;}
        }else{
            I id=s*inv[r]%R;
            if(id){left-=row[id-1]==0;row[id-1]=z;}
        }
    }
    I process(I id,Row &row){
        row.fill(0);k=id;d=e[id];left=R-1;
        if(!k||k==K)return left;
        memset(slot,0,buckets*8);
        for(I start=0;start<span&&(left||start%2048);start+=block){
            prep(start);
            I n=0;
            for(I i=0;i<block;i++){
                __builtin_prefetch(slot+keys[(i+48)%block],1,3);
                U a=slot[keys[i]],b=data[i];
                slot[keys[i]]=b;
                old[n]=a;cur[n]=b;
                n+=(((a^b)>>tbits)==0)&(a!=0);
            }
            actual+=n;
            for(I i=0;i<n;i++)match(cur[i],old[i],row);
            pos+=block;
        }
        return left;
    }
};

int main(int argc,char**argv){
    check(argc==4);
    init(argv[1]);
    I start=atoi(argv[2]),end=atoi(argv[3]);
    check(start<end&&end<=K+1);
    constexpr I step=256;
    double t=omp_get_wtime();
    std::vector<Row>buf[2];
    for(auto &v:buf)v.resize(step);
    std::thread writer;
    U miss=0,visits=0,act=0;
    #pragma omp parallel
    {
        Search c;
        for(I x=start,side=0;x<end;x+=step,side^=1){
            I len=std::min(step,end-x);
            #pragma omp for schedule(dynamic,2) reduction(+:miss,visits,act)
            for(I j=0;j<len;j++){
                c.actual=c.pos=0;
                miss+=c.process(x+j,buf[side][j]);
                visits+=c.pos;act+=c.actual;
            }
            #pragma omp single
            {
                if(writer.joinable())writer.join();
                writer=std::thread([side,len,&buf](){
                    check(fwrite(buf[side].data(),sizeof(Row),len,stdout)==len);
                    check(!fflush(stdout));
                });
                double tt=omp_get_wtime()-t;
                fprintf(stderr,"%u miss=%lu elapsed=%.2fs visits=%.2f matches=%.2f Mrate=%.2f ETA=%.1fmin\n",
                    x+len,miss,tt,double(visits)/(x+len-start),double(act)/(x+len-start),visits/tt/1e6,tt*(end-x-len)/(x+len-start)/60);
            }
        }
    }
    if(writer.joinable())writer.join();
}
