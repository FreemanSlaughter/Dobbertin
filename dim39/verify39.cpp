// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Replay every degree-39 subgroup witness, independently of the search.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <numeric>
#include <string>
#include <vector>

namespace {
using U=std::uint64_t;
using V=__uint128_t;
constexpr U M=(U(1)<<39)-1,P=U(8191)*121369,R=7*79,K=U(8190)*121368/78,beta=886479183;
static_assert(P*R==M && K==12743640);
void require(bool ok,const char *why){
    if(!ok){std::fprintf(stderr,"failure: %s\n",why); std::exit(2);}
}
bool prime(U x){
    for(U j=2;j*j<=x;j++)if(x%j==0)return false;
    return x>1;
}
U pow_p(U a,U n){
    U z=1;
    for(;n;n>>=1,a=a*a%P)if(n&1)z=z*a%P;
    return z;
}
// Polynomial multiplication modulo X^39 + X^4 + 1.
inline U mul(U a,U b){
    V z=V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
    U h=U(z>>39);
    U t=(U(z)&M)^h^(h<<4);
    return (t&M)^(t>>39)^((t>>39)<<4);
}
U power(U a,U n){
    U z=1;
    for(;n;n>>=1,a=mul(a,a))if(n&1)z=mul(z,a);
    return z;
}
void group_checks(){
    require(power(2,M)==1,"field generator");
    for(U p:{7,79,8191,121369})require(prime(p)&&power(2,M/p)!=1,"prime factor");
    require(pow_p(2,39)==1&&pow_p(2,3)!=1&&pow_p(2,13)!=1,"doubling order");
    require(pow_p(beta,K)==1,"beta order");
    U v=K;
    for(U q:{2,3,5,7,13,389}){
        require(prime(q)&&K%q==0&&pow_p(beta,K/q)!=1,"exact beta order");
        while(v%q==0)v/=q;
        if(78%q==0){
            U h=pow_p(beta,K/q);
            for(U x=1,i=0;i<39;i++,x=2*x%P)
                require(x!=h&&P-x!=h,"subgroup intersection");
        }
    }
    require(v==1,"K factorization");
}
// Enumerate all small-field powers by consecutive multiplication.
template<unsigned n,unsigned tail>
auto restrictions(){
    constexpr unsigned m=(1u<<n)-1;
    auto product=[](unsigned x,unsigned y){
        unsigned z=0;
        for(;y;y>>=1){
            if(y&1)z^=x;
            x<<=1;
            if(x>m)x^=m+1+tail;
        }
        return z;
    };
    std::array<bool,m> good{};
    std::array<unsigned,m+1> val{};
    for(unsigned i=1;i<=m;i++)val[i]=1;
    for(unsigned d=1;d<=m;d++){
        for(unsigned i=1;i<=m;i++)val[i]=product(val[i],i);
        require((val[2]==1)==(d==m),"small field generator");
        std::array<bool,m+1> seen{};
        bool unique=true;
        for(unsigned i=0;i<m;i+=2){
            unsigned t=val[i]^val[i+1];
            if(seen[t]){unique=false;break;}
            seen[t]=true;
        }
        good[d%m]=unique;
    }
    return good;
}
U powtab[3][8192];
U gamma(U e){
    return mul(mul(powtab[0][e&8191],powtab[1][(e>>13)&8191]),powtab[2][e>>26]);
}
U times(U a,U b){
    V t=V(a)*b;
    U z=(U(t)&M)+U(t>>39);
    return z<M?z:z-M;
}
U join(U e,U s){
    static const U inv=[](){
        for(U j=1;j<R;j++)if(j*P%R==1)return j;
        std::abort();
    }();
    return e+P*((s+R-e%R)*inv%R);
}
FILE *open_read(const char* path){
    FILE *f=std::fopen(path,"rb");require(f,"open file");return f;
}
void done(FILE *f){
    require(std::fgetc(f)==EOF&&std::feof(f)&&!std::ferror(f),"extra data or read error");
    std::fclose(f);
}
}
int main(int argc,char**argv){
    require(argc==5,"usage: verify39 logs.bin first-row end-row witnesses.bin");
    U begin=std::stoull(argv[2]),end=std::stoull(argv[3]);
    require(begin<end&&end<=546157,"row range");
    group_checks();
    auto small=restrictions<3,3>();
    auto large=restrictions<13,27>();
    require(std::count(small.begin(),small.end(),true)==3&&
            std::count(large.begin(),large.end(),true)==351,"subfield counts");
    std::vector<U> lifts;
    for(U s=1;s<R;s++)if(std::gcd(s,R)==1&&small[s%7])lifts.push_back(s);
    require(lifts.size()==234,"lift count");
    std::vector<U> L(K),a(K);
    auto log=open_read(argv[1]);
    require(std::fread(L.data(),sizeof(U),K,log)==K,"log table size");
    done(log);
    for(U t=0;t<3;t++){
        U step=power(2,U(1)<<(13*t));
        powtab[t][0]=1;
        for(U j=1;j<8192;j++)powtab[t][j]=mul(powtab[t][j-1],step);
    }
    U b=1;
    for(U j=0;j<K;j++){
        a[j]=R*b;
        require(L[j]<M&&gamma(L[j])==(gamma(a[j])^1),"subgroup coordinates");
        b=b*beta%P;
    }
    auto cert=open_read(argv[4]);
    U rows=0,rejected=0,missing=0;
    std::array<U,234> words;
    for(U k=0;k<=K/2;k++)for(U neg:{0,1}){
        U e=neg?P-a[k]/R:a[k]/R;
        if(!large[e%8191])continue;
        U rank=rows++;
        if(rank<begin||rank>=end)continue;
        require(std::fread(words.data(),sizeof(U),words.size(),cert)==words.size(),"short witness file");
        for(U c=0;c<lifts.size();c++){
            U d=join(e,lifts[c]),w=words[c];
            if(!w){std::printf("%llu\n",(unsigned long long)d);missing++;continue;}
            U j=w&0xffffff,t=(w>>24)&0xffffff,h=w>>48;
            require(t<j&&j<K&&h<39,"input range");
            U ay=times(a[t],U(1)<<h);
            require(a[j]!=ay&&a[j]!=M-ay,"same unordered pair");
            // Direct field equality with denominators cleared.
            U f=times(d,U(1)<<h);
            U left=mul(1^gamma(times(d,a[j])),gamma(times(f,L[t])));
            U right=mul(1^gamma(times(f,a[t])),gamma(times(d,L[j])));
            require(left==right,"false collision");
            rejected++;
        }
    }
    done(cert);
    require(rows==546157&&rejected+missing==234*(end-begin),"total coverage");
    require(std::fflush(stdout)==0,"writing unresolved list");
    std::fprintf(stderr,"rows [%llu,%llu) rejected %llu unresolved %llu\n",
        (unsigned long long)begin,(unsigned long long)end,
        (unsigned long long)rejected,(unsigned long long)missing);
}
