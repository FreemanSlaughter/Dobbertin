// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Subgroup derivative collisions on F_(2^37).
#include "hash37.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
#include <sys/mman.h>
using U=uint64_t;
using I=uint32_t;
constexpr I P=616318177,R=223,K=8328624,g=316079027;
constexpr U M=U(P)*R;
void check(bool c){if(!c)abort();}
using Row=std::array<U,R-1>;
I A[2*K],e[K+1],inv[R],rot[R][37];
uint16_t mom[4][1024];
uint8_t phase[37*1024];
uint8_t B[2*K];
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
        for(I j=1;j<R;j++)if(i*j%R==1)inv[i]=j;
        for(I p=0;p<37;p++)rot[i][p]=(U(i)<<p)%R;
    }
    for(I l=0;l<4;l++)for(I x=1;x<1024;x++){
        I t=__builtin_ctz(x)+10*l;
        mom[l][x]=mom[l][x&(x-1)]+1024+t;
    }
    for(I w=1;w<37;w++)for(I v=0;v<37;v++)
        for(I t=w*v%37;t<1024;t+=37)phase[1024*w+t]=v;
}
inline I angle(U x){
    return phase[mom[0][x&1023]+mom[1][(x>>10)&1023]+mom[2][(x>>20)&1023]+mom[3][x>>30]];
}
constexpr I BITS=18;
constexpr I posbits=20,span=1u<<posbits,mask=span-1;
constexpr I buckets=1<<BITS,block=4096;
struct Search{
    alignas(64) I keys[block];
    std::vector<I> slot=std::vector<I>(buckets);
    I left,k,d;
    U pos=0,hits=0,actual=0;
    inline U value(I j){return R*U((A[j+k]+P-U(A[j])*d%P)%P);}
    inline void match(I j,I t,Row &row){
        hits++;
        if(t>=j)return;
        U x=value(j), y=value(t);
        I b=(angle(x)+37-angle(y))%37;
        if(x!=(((y<<b)&M)|(y>>(37-b))))return;
        actual++;
        I r=(B[j]+R-rot[B[t]][b])%R;
        I s=(B[j+k]+R-rot[B[t+k]][b])%R;
        U w=U(j)|(U(t)<<24)|(U(b)<<48);
        if(!r){
            if(!s){for(auto &a:row)if(!a)a=w;left=0;}
        }else{
            I id=s*inv[r]%R;
            if(id&&row[id-1]==0){row[id-1]=w;left--;}
        }
    }
    I process(I id,Row &row){
        row.fill(0);k=id;d=e[id];left=R-1;
        if(!k||k==K)return left;
        for(I start=0;start<span&&left;start+=block){
            apn37::pass<4>(A+start,A+start+k,keys,block,d);
            I todo[2*block],n=0;
            for(I i=0;i<block;i++){
                I j=start+i,x=keys[i],s=x&(buckets-1);
                I w=((x<<(posbits-BITS))^(k<<posbits))&~mask;
                I old=slot[s];slot[s]=w|j;
                if(__builtin_expect(((old^w)>>posbits)==0,0))
                    {todo[n++]=j;todo[n++]=old&mask;}
            }
            for(I i=0;i<n;i+=2)match(todo[i],todo[i+1],row);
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
    constexpr I step=8192;
    double t=omp_get_wtime();
    std::vector<Row>buf(step);
    U miss=0,visits=0,matches=0,act=0;
    #pragma omp parallel
    {
        Search c;
        for(I x=start;x<end;x+=step){
            I len=std::min(step,end-x);
            #pragma omp for schedule(dynamic,16) reduction(+:miss,visits,matches,act)
            for(I j=0;j<len;j++){
                c.hits=c.actual=c.pos=0;
                miss+=c.process(x+j,buf[j]);
                visits+=c.pos;matches+=c.hits;act+=c.actual;
            }
            #pragma omp single
            {
                check(fwrite(buf.data(),sizeof(Row),len,stdout)==len);
                check(!fflush(stdout));
                double tt=omp_get_wtime()-t;
                fprintf(stderr,"%u miss=%lu elapsed=%.2fs visits=%.2f hits=%.2f actual=%.2f Mrate=%.2f ETA=%.1fmin\n",
                    x+len,miss,tt,double(visits)/(x+len-start),double(matches)/(x+len-start),double(act)/(x+len-start),visits/tt/1e6,tt*(end-x-len)/(x+len-start)/60);
            }
        }
    }
}
