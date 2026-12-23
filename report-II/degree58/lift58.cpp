#include "field.hpp"
#include <omp.h>
constexpr Z q=1<<29,M=q-1,N=q+1;
static Z A[1<<14],B[1<<15],L[4][256];
inline Z mul(Z x,Z y){
    U w=clprod(x,y);
    U t=w>>29;
    w=(w&M)^t^(t<<2);
    t=w>>29;
    return (w&M)^t^(t<<2);
}
inline Z prodexp(U t){
    t=(t&M)+(t>>29);
    if(t>=M)t-=M;
    return mul(A[t&16383],B[t>>14]);
}
inline Z coord(Z z){return L[0][z&255]^L[1][(z>>8)&255]^L[2][(z>>16)&255]^L[3][z>>24];}
// The low bits 001 identify a cyclic shift. Keep all matches, dropping
// the three fixed bits to get a 26-bit address.
static U bits[1<<20];
inline void mark(Z z){
    U v=coord(z);v|=v<<29;
    for(Z m=(v&~(v>>1)&~(v>>2))&M;m;m&=m-1){
        Z a=((v>>countr_zero(m))&M)>>3;
        bits[a>>6]|=U(1)<<(a&63);
    }
}
inline bool hit(Z z){
    U v=coord(z);v|=v<<29;
    Z m=(v&~(v>>1)&~(v>>2))&M;
    Z a=((v>>countr_zero(m))&M)>>3;
    return m&&((bits[a>>6]>>(a&63))&1);
}
vector<pair<Z,Z>> samples;
void prepare(){
    Z x=1;for(auto& a:A){a=x;x=mul(x,2);}
    Z y=1;for(auto& b:B){b=y;y=mul(y,x);}
    for(int k=0;k<4;k++)for(Z a=0;a<256;a++){
        Z z=(a<<(k*8))&M,v=0;
        for(int i=0;i<29;i++){
            v|=(Z(popcount(z&0x1c585859u)&1)<<i);
            z=mul(z,z);
        }
        L[k][a]=v;
    }
    Z span[29]={};int rank=0;
    for(int i=0;i<29;i++){
        Z z=coord(1u<<i);
        while(z){
            Z& b=span[countr_zero(z)];
            if(!b){b=z;rank++;break;}
            z^=b;
        }
    }
    require(rank==29,"coordinates");
    vector<Z> log(q);
    x=1;for(Z i=0;i<M;i++){
        log[x]=i;x=(x<<1)^((x>>28)?(q+5):0);
    }
    vector<bool> used(q);
    samples.reserve(10000000);
    for(Z a=2;a<q;a+=2){
        if(used[a])continue;
        Z b=a;
        for(int i=0;i<29;i++){used[b]=used[b^1]=true;b=mul(b,b);}
        samples.emplace_back(log[a],log[a+1]);
    }
}
int main(int argc,char**argv){
    double start=omp_get_wtime();
    Field F(29);
    const Z c=F.generator_trace();
    require(F.primitive()==2,"base generator");
    prepare();
    require(samples.size()==9256395,"sample size");
    printf("m=29 q=%u tail=%u alpha=2 c=%u base=%zu known=%zu\n",
           q,F.p,c,standard(29).size(),standard(58).size());fflush(stdout);
    constexpr Z T=N/3;
    // C[k] = gamma^(3k)+gamma^(-3k), period N/3.
    vector<Z> C(T/2+1);C[1]=F.C(c,3);
    for(Z i=2;i<=T/2;i++)C[i]=mul(C[1],C[i-1])^C[i-2];
    auto good=standard(58);
    auto sub=standard(29);
    vector<Z> left(T/2+1);
    int index=0;
    for(I e:sub){
        index++;
        if(argc>1&&index<atoi(argv[1]))continue;
        if(argc>2&&index>atoi(argv[2]))break;
        fill(begin(bits),end(bits),0);
        mark(1);
        for(auto [a,b]:samples)mark(prodexp(a*e)^prodexp(b*e));
        Z size=0;
        Z scale=F.power(c,M-e);
        for(Z k=1;k<=T/2;k++){
            left[size]=k;
            size+=!hit(mul(C[k],scale));
        }
        for(Z j=3;j<256;j+=2){
            scale=F.power(F.C(c,j),M-e);
            Z s=0;
            for(Z i=0;i<size;i++){
                Z k=left[i];
                Z a=U(k)*j%T;
                a=min(a,T-a);
                left[s]=k;
                s+=!hit(mul(C[a],scale));
            }
            size=s;
        }
        printf("e=%ld left=%u",e,size);
        require(size<=50,"too many survivors");
        for(Z i=0;i<size;i++){
            I t=3*left[i],u=e-t;
            if(u&1)u+=N;
            I d=rot(e+mod(u/2,N)*M,58);
            printf(" %ld%s",d,good.count(d)?"":"?");
        }
        printf("\n");fflush(stdout);
        fprintf(stderr,"%d %.2f\n",index,omp_get_wtime()-start);
    }
}
