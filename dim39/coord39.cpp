// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Coordinates of subgroup inputs in degree 39.
#include <algorithm>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <immintrin.h>
#include <vector>
#include <omp.h>
using U=uint64_t;
using I=uint32_t;
using V=__uint128_t;
constexpr U M=(U(1)<<39)-1;
constexpr I P=994133479,R=553,K=12743640,beta=886479183;
void check(bool b){if(!b)abort();}
inline V cl(U a,U b){return V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));}
inline U mul(U a,U b){
    V z=cl(a,b);
    U v=(U(z)&M)^U(cl(U(z>>39),17));
    return (v&M)^U(cl(v>>39,17));
}
U power(U a,U e){
    U b=1;
    while(e){
        if(e&1)b=mul(b,a);
        a=mul(a,a);
        e>>=1;
    }
    return b;
}
constexpr I width=25;
constexpr U mask=(U(1)<<width)-1;
struct Table{
    std::vector<U> tab=std::vector<U>(mask+1,0);
    I hash(U x)const{return (x*0x9e3779b97f4a7c15ULL)>>(64-width);}
    void put(U x,I j){
        I pos=hash(x);
        while(tab[pos])pos=(pos+1)&mask;
        tab[pos]=(x<<24)|j;
    }
    template<class F>void find(U x,F act)const{
        for(I p=hash(x);tab[p];p=(p+1)&mask)
            if((tab[p]>>24)==x)act(tab[p]&0xffffff);
    }
};
int main(){
    double t0=omp_get_wtime();
    check(power(2,M)==1&&power(2,M/7)!=1&&power(2,M/79)!=1&&power(2,M/8191)!=1&&power(2,M/121369)!=1);
    std::vector<I> ij(K);
    I i=1;
    for(I j=0;j<K;j++){
        ij[j]=i;
        i=U(i)*beta%P;
    }
    check(i==1);
    U h=power(2,R),r=power(2,P);
    U small[R];
    for(I j=0;j<R;j++)small[j]=power(r,j);
    std::vector<U> proj(K),L(K,0);
    #pragma omp parallel for
    for(I j=0;j<K;j++){
        U y=power(h,ij[j])^1;
        proj[j]=power(y,R);
        U b=power(y,P);
        I s=std::find(small,small+R,b)-small;
        check(s<R);
        L[j]=s;
    }
    Table tab;
    for(I j=0;j<K;j++)tab.put(proj[j],j);
    fprintf(stderr,"table %.2f\n",omp_get_wtime()-t0);
    I inv=1;
    while(P*U(inv)%R!=1)inv++;
    constexpr I block=8192;
    U step=power(h,8);
    #pragma omp parallel for
    for(I n=0;n<P;n+=block){
        U x[8];
        for(I j=0;j<8;j++)x[j]=power(h,n+j);
        for(I l=n;l<std::min(n+block,P);l+=8){
            for(I j=0;j<8&&l+j<P;j++)
                tab.find(x[j],[&](I z){
                    I a=l+j;
                    L[z]=a+U(P)*(((L[z]+R-a%R)*inv)%R);
                });
            for(I j=0;j<8;j++)x[j]=mul(x[j],step);
        }
    }
    fprintf(stderr,"coordinates %.2f\n",omp_get_wtime()-t0);
    #pragma omp parallel for
    for(I j=0;j<K;j++)check(L[j]<M&&power(2,L[j])==(power(h,ij[j])^1));
    check(fwrite(L.data(),sizeof(U),K,stdout)==K);
    fprintf(stderr,"validated %.2f\n",omp_get_wtime()-t0);
}
