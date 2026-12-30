// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Independent scalar check. No inclusion of search code.
// g++ -std=c++20 -O3 verify.cpp -o verify
// ./verify C31.bin < records.bin > unresolved.txt
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
using U=std::uint64_t;
using I=std::uint32_t;
constexpr U M=(U(1)<<31)-1, order=(M-1)/31, K=order/2, beta=1143995257, limit=65536;
static_assert(std::endian::native==std::endian::little);
void check(bool ok,const char* reason){
    if(!ok){std::fprintf(stderr,"verify: %s\n",reason);std::exit(2);}
}
bool prime(U x){
    if(x<2)return false;
    for(U i=2;i*i<=x;i++)if(x%i==0)return false;
    return true;
}
U powmod(U a,U n){
    U v=1;
    for(;n;n>>=1,a=(a*a)%M)if(n&1)v=(v*a)%M;
    return v;
}
I multiply(I x,I y){
    I v=0;
    for(;y;y>>=1){
        if(y&1)v^=x;
        x<<=1;
        if(x>M)x^=(I(1)<<31)|9u;
    }
    return v;
}
I power(I x,U n){
    I y=1;
    for(;n;n>>=1,x=multiply(x,x))if(n&1)y=multiply(y,x);
    return y;
}
constexpr I width=1<<16;
I low[width],high[width/2];
I gamma_power(U i){
    return multiply(low[i&(width-1)],high[i>>16]);
}
void setup(){
    check(prime(M)&&prime(31)&&powmod(2,31)==1,"M or rotation order");
    check(order==2*9*7*11*151*331 && std::gcd(order,U(31))==1,"order factorization");
    check(powmod(7,31)==beta && powmod(beta,K)==M-1,"beta");
    for(U p:{2,3,7,11,151,331})
        check(prime(p)&&powmod(beta,order/p)!=1,"beta order");
    check(power(2,M)==1,"field order");
    low[0]=high[0]=1;
    for(I i=1;i<width;i++)low[i]=multiply(low[i-1],2);
    I step=power(2,width);
    for(I i=1;i<width/2;i++)high[i]=multiply(high[i-1],step);
}
int main(int argc,char**argv){
    check(argc==2,"usage: verify C31.bin < records.bin");
    setup();
    std::vector<I> c(K+limit);
    auto fp=std::fopen(argv[1],"rb");
    check(fp&&std::fread(c.data(),sizeof(I),K,fp)==K,"missing coordinates");
    check(std::fgetc(fp)==EOF&&!std::ferror(fp),"extra coordinates");
    std::fclose(fp);
    U a=1;
    for(U j=0;j<K;j++,a=a*beta%M){
        check(c[j]<M && (gamma_power(a)^1)==gamma_power(c[j]),"coordinate mismatch");
        if(j<limit)c[j+K]=(c[j]+M-a)%M;
    }
    std::fprintf(stderr,"checked %lu field coordinates\n",K);
    U d=1,miss=0;
    constexpr U batch=1<<15;
    static U words[batch];
    for(U start=0;start<=K;start+=batch){
        U count=std::min(K+1-start,batch);
        check(std::fread(words,sizeof(U),count,stdin)==count,"short record file");
        for(U ii=0;ii<count;ii++,d=d*beta%M){
            U k=start+ii,w=words[ii];
            if(!w){std::printf("%lu %lu\n",k,d);++miss;continue;}
            U j=w&65535,t=(w>>16)&65535,b=w>>32;
            check(t<j && b<31,"invalid input labels");
            U y=(c[k+j]+M-(d*c[j])%M)%M;
            U z=(c[k+t]+M-(d*c[t])%M)%M;
            check(y==(z<<b)%M,"false derivative collision");
        }
    }
    check(std::fgetc(stdin)==EOF&&!std::ferror(stdin),"extra witness data");
    check(!std::fflush(stdout),"error writing unresolved rows");
    std::fprintf(stderr,"rows %lu collisions %lu unresolved %lu\n",K+1,K+1-miss,miss);
}
