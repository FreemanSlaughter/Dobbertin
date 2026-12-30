// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Cubic conjugacy witnesses. The separate verifier validates the complete
// table and recomputes every congruence needed for a rejection.
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
#include <numeric>
#include <immintrin.h>
#include <omp.h>
using I=uint32_t;using U=uint64_t;using V=__uint128_t;using T=uint16_t;
constexpr I q=32768,m=q-1,H=14709241,N=73*H,K=23310,W=14*K,R=631,S=23311;
constexpr U M=(1ull<<45)-1;
constexpr T Z=65535;
static_assert(U(m)*N==M && R*S==H);
void check(bool b){if(!b)abort();}
inline V cl(U x,U y){return V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),_mm_cvtsi64_si128(y),0));}
inline U mul(U x,U y){
    V a=cl(x,y);
    U b=(U(a)&M)^U(cl(U(a>>45),27));
    return (b&M)^U(cl(b>>45,27));
}
U fpow(U x,U e){U a=1;for(;e;e>>=1,x=mul(x,x))if(e&1)a=mul(x,a);return a;}
I powi(U x,I e,I n){U a=1;for(;e;e>>=1,x=x*x%n)if(e&1)a=a*x%n;return a;}
U lift(I p){U t=N/p;return t*powi(t%p,p-2,p);}
T table[73][W];
U hv[65536];T idx[65536];
I hashv(U z){return (z*0x9e3779b97f4a7c15ull)>>48;}
void coordinates(){
    check(fpow(2,M)==1);for(I p:{7,31,73,151,631,23311})check(fpow(2,M/p)!=1);
    U z=fpow(2,N),y=1;
    for(I i=0;i<m;i++){
        I a=hashv(y);
        while(hv[a])a=(a+1)&65535;
        hv[a]=y;idx[a]=i;
        y=mul(y,z);
    }
    // T(y)=y+y^q+y^(q*q). Multiply three independent coordinate factors.
    static U f[3][K][3];
    for(I l=0;l<3;l++){
        I p=l==0?R:l==1?S:73;
        I count=l==0?14:l==1?K:73;
        U g=fpow(2,lift(p)*m);
        for(I i=0;i<count;i++){
            U v=fpow(g,l==0?powi(362,i,R):l==1?powi(3,i,S):i);
            for(int j=0;j<3;j++){f[l][i][j]=v;v=fpow(v,q);}
        }
    }
    #pragma omp parallel for schedule(dynamic)
    for(I t=0;t<73*14;t++){
        I u=t/14,a=t%14;U c[3];
        for(I i=0;i<3;i++)c[i]=mul(f[0][a][i],f[2][u][i]);
        for(I b=0;b<K;b++){
            U x=0;
            for(I i=0;i<3;i++)x^=mul(c[i],f[1][b][i]);
            T val=Z;
            if(x){
                I h=hashv(x);
                while(hv[h]!=x){check(hv[h]);h=(h+1)&65535;}
                val=idx[h];
            }
            table[u][a*K+b]=val;
        }
    }
    auto h=fopen("trace.bin","wb");check(h&&fwrite(table,2,W*73,h)==W*73&&!fclose(h));
}
std::vector<I> apn(I n,I tail){
    I m0=(1u<<n)-1;
    std::vector<I> E(m0),L(m0+1),seen(m0+1),out;
    I a=1;
    for(I k=0;k<m0;k++){
        E[k]=a;L[a]=k;a*=2;if(a>m0)a^=m0+1+tail;
    }
    check(a==1);for(I k=0;k<m0;k++)check(L[E[k]]==k);
    for(I e=1;e<m0;e++){
        seen[1]=e;bool pass=true;
        for(I x=2;x<m0;x+=2){
            I v=E[L[x]*e%m0]^E[L[x+1]*e%m0];
            if(seen[v]==e){pass=false;break;}seen[v]=e;
        }
        if(pass)out.push_back(e);
    }
    return out;
}
constexpr int C=315;
using Record=std::array<I,C>;
std::vector<I> E9,E15,rows;
T match[m], inv[m+1];
struct Entry {I row,e,c,j;};
std::vector<Entry> extra;
void inputs(){
    E9=apn(9,17); E15=apn(15,3);check(E9.size()==117&&E15.size()==C);
    for(int i=0;i<C;i++)match[E15[i]]=i+1;
    for(I x=1;x<m;x++)if(std::gcd(x,m)==1)inv[x]=powi(x,27000-1,m);
    for(I x=1;x<m;x++)if(inv[x])check(x*inv[x]%m==1);
    for(I a=0;a<14;a++)for(I b=0;b<K;b++){
        I d=a*K+b;
        if(d<=((14-a)%14)*K+(K-b)%K)rows.push_back(d);
    }
    check(rows.size()==163172);
}
inline I sh(I x,I y){I r=x+y;return r<K?r:r-K;}
I initial(I row,Record &hits){
    hits.fill(0);int left=C;I a=row/K,b=row%K;
    for(I h=0;h<14 && left;h++){
        const T *base=table[0]+h*K;
        const T *other=table[0]+((h+a)%14)*K;
        for(I j=0;j<K;j++){
            I x=base[j],y=other[sh(j,b)];
            if(x==Z||y==Z||!inv[x])continue;
            I k=match[inv[x]*y%m];
            if(k&&!hits[k-1]){
                hits[k-1]=h*K+j+1;
                if(!--left)return 0;
            }
        }
    }
    return left;
}
I extra_test(I row,I e,I c){
    I a=row/K,b=row%K;
    for(I u=1;u<73;u++)for(I h=0;h<14;h++){
        const T *base=table[u]+h*K;
        const T *other=table[u*c%73]+((h+a)%14)*K;
        for(I j=0;j<K;j++){
            I x=base[j],y=other[sh(j,b)];
            if((x==Z?Z:e*x%m)==y)return u*W+h*K+j+1;
        }
    }
    return 0;
}
int main(int argc,char**argv){
    check(argc==3);
    double start=omp_get_wtime();
    inputs();coordinates();
    fprintf(stderr,"table %.3fs\n",omp_get_wtime()-start);
    I lo=atoi(argv[1]),hi=atoi(argv[2]);check(hi<=rows.size()&&lo<hi);
    std::vector<Record> data(hi-lo);
    for(I first=lo;first<hi;first+=4096){
        I last=std::min(hi,first+4096);
        #pragma omp parallel for schedule(dynamic,32)
        for(I i=first;i<last;i++)initial(rows[i],data[i-lo]);
        for(I i=first;i<last;i++)for(I j=0;j<C;j++)if(!data[i-lo][j])
            for(I t:E9)if(t%7==E15[j]%7)extra.push_back({rows[i],E15[j],t%73,0});
        fprintf(stderr,"%u initial complete, %zu extra, %.3fs\n",last,extra.size(),omp_get_wtime()-start);
    }
    FILE *f=fopen("first.bin","wb");
    check(f&&fwrite(data.data(),sizeof(Record),hi-lo,f)==hi-lo&&!fclose(f));
    for(I first=0;first<extra.size();first+=32768){
        I last=std::min(I(extra.size()),first+32768);
        #pragma omp parallel for schedule(dynamic,32)
        for(I i=first;i<last;i++){auto &t=extra[i];t.j=extra_test(t.row,t.e,t.c);}
        fprintf(stderr,"extra %u/%zu %.3fs\n",last,extra.size(),omp_get_wtime()-start);
    }
    I missing=0;
    for(auto z:extra){
        if(!z.j)missing++;
        printf("%u %u %u %u\n",z.row,z.e,z.c,z.j);
    }
    fprintf(stderr,"missing %u, %.3fs\n",missing,omp_get_wtime()-start);
}
