#include "field.hpp"
#include <omp.h>
#include <bit>
#include <cstring>
using namespace std;
constexpr int n=29;
constexpr Z q=1<<n,M=q-1;
static Z A[1<<14],B[1<<15],L[4][256];
constexpr Z K=40000;
static Z index1[K],index2[K];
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
inline Z rev(Z x){
    x=__builtin_bswap32(x);
    x=((x&0x55555555u)<<1)|((x>>1)&0x55555555u);
    x=((x&0x33333333u)<<2)|((x>>2)&0x33333333u);
    x=((x&0x0f0f0f0fu)<<4)|((x>>4)&0x0f0f0f0fu);
    return x;
}
inline Z key(Z z){
    Z a=coord(z);
    Z b=a&((a<<1)|(a>>28));
    U t=clprod(a,rev(b)>>3);
    Z c=(t&M)^(t>>29);
    return c*0x9e3779b9u;
}
void prepare(){
    double t0=omp_get_wtime();
    Z x=1;for(auto& a:A){a=x;x=mul(x,2);}
    Z y=1;for(auto& b:B){b=y;y=mul(y,x);}
    for(int k=0;k<4;k++)for(Z a=0;a<256;a++){
        Z z=(a<<(k*8))&M,v=0;
        for(int i=0;i<n;i++){
            v|=(Z(popcount(z&0x1c585859u)&1)<<i);
            z=mul(z,z);
        }
        L[k][a]=v;
    }
    // Here n=29 is prime, each non-binary input has a full Frobenius orbit.
    vector<Z> log(200000);
    x=1;for(Z i=0;i<M;i++){
        if(x<log.size())log[x]=i;
        x=(x<<1)^((x>>28)?(q+5):0);
    }
    require(x==1 && Field(29).primitive()==2,"power cycle");
    vector<bool> used(q);
    for(Z r=0,k=0;r<K;k++){
        Z a=2*k+2;require(a+1<log.size(),"small logs");if(used[a])continue;
        Z b=a;
        for(int i=0;i<n;i++){used[b]=used[b^1]=true;b=mul(b,b);}
        index1[r]=log[a];index2[r]=log[a+1];r++;
    }
    fprintf(stderr,"prepared in %.2fs\n",omp_get_wtime()-t0);
}
bool small(Z e){
    Z x=e;
    for(int i=1;i<n;i++){
        x=((x<<1)&M)|(x>>28);
        if(x<e)return false;
    }
    return true;
}
inline Z deriv(Z e,Z i){
    return prodexp(U(index1[i])*e)^prodexp(U(index2[i])*e);
}
static bool witness(Z e,Z i,Z j){
    Z z=deriv(e,i),y=deriv(e,j);
    for(int r=0;r<n;r++){if(z==y)return true;z=mul(z,z);}
    return false;
}
struct Map{
    static constexpr int R=15;
    U tab[1<<R]={};
    Z test(Z e){
        for(Z i=0;i<K;i++){
            Z z=deriv(e,i);
            Z h=key(z);
            U& a=tab[h>>(32-R)];
            U old=a;
            U tag=(U(e)<<32)|(h&65535);
            a=tag|(i<<16);
            if((old&~U(0xffff0000))==tag){
                Z j=(old>>16)&65535;
                if(witness(e,i,j))return (i<<16)|j;
            }
        }
        return 0;
    }
};
int main(int argc,char**argv){
    prepare();
    auto known=standard(29);
    Z start=argc>1?atoi(argv[1]):1,end=argc>2?atoi(argv[2]):M;
    double t=omp_get_wtime();
    U trial=0,total=0;
    constexpr Z block=1<<14;
    #pragma omp parallel reduction(+:trial,total)
    {
    Map m;
    #pragma omp for schedule(dynamic,1) ordered
    for(Z lo=start;lo<end;lo+=block){
        vector<Z> results;
        U sum=0;
        for(Z e=lo;e<min(end,lo+block);e+=2){
            if(!small(e)||gcd(e,M)!=1||rot(inverse(e,M),29)<e||known.count(e))continue;
            Z r=m.test(e);
            if(!r){fprintf(stderr,"unresolved %u\n",e);continue;}
            results.push_back(r);sum+=(r>>16)+1;
        }
        trial+=sum;total+=results.size();
        #pragma omp ordered
        {
            fwrite(results.data(),4,results.size(),stdout);
            fflush(stdout);
            fprintf(stderr,"%u %zu %lu %.2f\n",lo,results.size(),sum,omp_get_wtime()-t);
        }
    }
    }
    fprintf(stderr,"total=%lu trials=%lu wall=%.2fs\n",total,trial,omp_get_wtime()-t);
}
