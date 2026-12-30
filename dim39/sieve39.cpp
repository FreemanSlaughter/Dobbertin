// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Subgroup derivative collisions over GF(2^39).
#include "hash39.hpp"
#include <algorithm>
#include <array>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <omp.h>
using U=uint64_t;
using I=uint32_t;
constexpr I P=994133479,R=553,K=12743640,g=886479183,D=234;
constexpr U M=U(P)*R;
void check(bool c){if(!c)abort();}
using Row=std::array<U,D>;
I A[2*K],e[K+1],inv[R],rot[R][39];
uint16_t B[2*K],si[R],opts[D];
std::vector<I> ids;
void candidates(){
    constexpr I m=8191;
    I L[m+1]={},E[m],seen[m+1]={};
    I x=1;
    for(I j=0;j<m;j++){
        E[j]=x;L[x]=j;
        x<<=1;if(x>m)x^=8192+27;
    }
    check(x==1 && E[1]!=1);
    bool apn[m]={};I cnt=0;
    for(I d=1;d<m;d++){
        bool ok=true;seen[1]=d;
        for(I i=2;i<m;i+=2){
            I z=E[L[i]*d%m]^E[L[i+1]*d%m];
            if(seen[z]==d){ok=false;break;}
            seen[z]=d;
        }
        if(ok){apn[d]=true;cnt++;}
    }
    check(cnt==351);
    for(I j=0;j<=K/2;j++){
        if(apn[e[j]%m])ids.push_back(2*j);
        if(apn[(P-e[j])%m])ids.push_back(2*j+1);
    }
    check(ids.size()==546157);
    cnt=0;
    for(I s=1;s<R;s++)if(s%79 && (s%7==3||s%7==5||s%7==6)){
        opts[cnt]=s;si[s]=++cnt;
    }
    check(cnt==D);
}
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
    check(e[K]==1);
    for(I i=1;i<R;i++){
        for(I j=1;j<R;j++)if(i*j%R==1)inv[i]=j;
        for(I p=0;p<39;p++)rot[i][p]=(U(i)<<p)%R;
    }
    candidates();
}
#ifndef BITS
#define BITS 18
#endif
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
        I b=0;
        for(;b<39&&x!=y;b++) y=((y<<1)&M)|(y>>38);
        if(b==39)return;
        actual++;
        I r=(B[j]+R-rot[B[t]][b])%R;
        I s=(B[j+k]+R-rot[B[t+k]][b])%R;
        U w=U(j)|(U(t)<<24)|(U(b)<<48);
        if(inv[r]){
            I id=si[s*inv[r]%R];
            if(id&&row[id-1]==0){row[id-1]=w;left--;}
        }else if((r%7!=0||s%7==0)&&(r%79!=0||s%79==0)){
            for(I i=0;i<D;i++)if(r*opts[i]%R==s&&row[i]==0){row[i]=w;left--;}
        }
    }
    I process(I id,Row &row){
        row.fill(0);k=id>>1;d=(id&1)?P-e[k]:e[k];left=D;
        if(!k)return left;
        for(I start=0;start<span&&left;start+=block){
            apn39::pass<4>(A+start,A+start+k,keys,block,d);
            I todo[2*block],n=0;
            for(I i=0;i<block;i++){
                I j=start+i,x=keys[i],s=x&(buckets-1);
                I w=((x<<(posbits-BITS))^(id<<posbits))&~mask;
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
    check(start<end&&end<=ids.size());
    constexpr I step=1024;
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
                miss+=c.process(ids[x+j],buf[j]);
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
