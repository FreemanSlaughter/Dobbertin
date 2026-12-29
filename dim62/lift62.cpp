// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Conjugate-pair sieve for degree 62 over degree 31.
// g++ -std=c++20 -O3 -march=native lift62.cpp -o lift62
// ./lift62 [first_row [last_row]] > lift62.log
#include <ctime>
#include <cstdio>
#include <cstdint>
#include <bit>
#include <cstdlib>
#include <immintrin.h>
#include <vector>
#include <set>
#include <algorithm>
#include <sys/mman.h>
using namespace std;
using U=uint64_t;
using I=uint32_t;
constexpr int n=31;
constexpr U q=1ull<<n,M=q-1,N=q+1;
constexpr I tail=9;
void check(bool x){if(!x)abort();}
inline U cl(I a,I b){return _mm_cvtsi128_si64(_mm_clmulepi64_si128(_mm_cvtsi32_si128(a),_mm_cvtsi32_si128(b),0));}
inline I mul(I a,I b){
    U z=cl(a,b);
    U t=z>>31;z=(z&M)^t^(t<<3);t=z>>31;
    return ((z&M)^t^(t<<3));
}
I power(I x,U d){
    I v=1;
    while(d){
        if(d&1)v=mul(v,x);
        x=mul(x,x);d>>=1;
    }
    return v;
}
I trace_power(I c,U j){
    I a=0,b=c;
    for(int h=bit_width(j)-1;h>=0;h--){
        I d=mul(a,b)^c;
        if(j>>h&1){a=d;b=mul(b,b);}else{b=d;a=mul(a,a);}
    }
    return a;
}
vector<U> factors(U a){
    vector<U> v;
    for(U h=2;h*h<=a;h++)if(a%h==0){
        v.push_back(h);do a/=h;while(a%h==0);
    }
    if(a>1)v.push_back(a);
    return v;
}
// C_j=gamma^j+gamma^(-j). Certify gamma of order N by testing C_j.
I generator(){
    check(power(2,M)==1);
    for(auto x:factors(M))check(power(2,M/x)!=1);
    auto fs=factors(N);
    for(I c=1;c<q;c++)if(!trace_power(c,N)){
        bool ok=true;
        for(U h:fs)ok&=trace_power(c,N/h)!=0;
        if(ok)return c;
    }
    abort();
}

constexpr I dim=1<<16;
I small[dim],large[dim];
inline I exp_x(U x){
    U t=(x&M)+(x>>n);
    if(t>=M)t-=M;
    return mul(small[t&65535],large[t>>16]);
}
constexpr I cap=I(1)<<27;
vector<I> logs;
// Retrieve x^e from logs of x and two short power tables.
void prepare(){
    small[0]=large[0]=1;
    for(I i=1;i<dim;i++)small[i]=mul(small[i-1],2);
    I s=power(2,dim);
    for(I i=1;i<dim;i++)large[i]=mul(large[i-1],s);
    logs.resize(cap);
    I x=1;
    for(U i=0;i<M;i++){
        if(x<cap)logs[x]=i;
        x=((x<<1)&M)^((x>>(n-1))*tail);
    }
    check(x==1);
    for(I i=1;i<cap;i++)check(exp_x(logs[i])==i);
}
struct Linear {
    I a[4][256];
    I operator()(I z)const{
        return a[0][z&255]^a[1][(z>>8)&255]^a[2][(z>>16)&255]^a[3][z>>24];
    }
    void init(const I *basis){
        for(I j=0;j<4;j++){
            a[j][0]=0;
            for(I k=1;k<256;k++)a[j][k]=a[j][k&(k-1)]^basis[8*j+countr_zero(k)];
        }
    }
} normal;
// Squaring rotates the 31 coordinates; certify linear independence.
void basis(){
    I tr[32]{};
    for(I f=1;;f++){
        I rank=0,v[n]{};
        for(I i=0;i<n;i++){
            I z=I(1)<<i,w=0;
            for(I j=0;j<n;j++){
                w|=I(popcount(z&f)&1)<<j;
                z=mul(z,z);
            }
            tr[i]=w;
            while(w){
                I &h=v[countr_zero(w)];
                if(!h){h=w;rank++;break;}
                w^=h;
            }
        }
        if(rank==n)break;
    }
    normal.init(tr);
}
constexpr I T=N/3,H=T/2;
using Count=unsigned long long;
// Every marked word is a conjugate of a known derivative image.
// Store all rotations with the low b bits equal to one as an integer.
// Removing these b fixed bits saves space without collisions.
template<int b>
struct Filter {
    static constexpr I size=1u<<(n-b-6);
    alignas(2097152) inline static U bits[size];
    Filter(){madvise(bits,sizeof(bits),MADV_HUGEPAGE);std::fill_n(bits,size,0ull);}
    static I match(U v) {
        I z=v;
        for(int i=1;i<b;++i)z&=~(v>>i);
        return z&M;
    }
    I queue[512],used=0;
    void flush(){
        for(I j=0;j<used;j++){I a=queue[j];bits[a>>6]|=1ull<<(a&63);}
        used=0;
    }
    inline void mark(I x) {
        U v=normal(x); v|=v<<n;
        for(I m=match(v);m;m&=m-1){
            I a=((v>>countr_zero(m))&M)>>b;
            __builtin_prefetch(bits+(a>>6),1,3);
            queue[used++]=a;
            if(used==512)flush();
        }
    }
    inline I key(I y) const {
        U v=y;v|=v<<n;
        I m=match(v);
        I a=((v>>countr_zero(m))&M)>>b;
        __builtin_prefetch(bits+(a>>6),0,3);
        return a | (I(m==0)<<31); // high bit means no suitable rotation
    }
    inline bool probe(I a) const {
        return ((a>>31)==0)&((bits[(a&M)>>6]>>(a&63))&1);
    }
};
constexpr int num=160;
Linear scales[num];
constexpr int block=1<<11;
vector<I> traces;
I c;
struct Rec {I k,x2,v,w;};
Rec rec[block];
template<int b>
void trial(I e,I cap1,I limit) {
    check(cap1<=cap && limit<=H);
    Filter<b> f;
    double start=double(std::clock())/CLOCKS_PER_SEC;
    f.mark(1);
    for(I i=2;i<cap1;i+=2){
        f.mark(exp_x(U(logs[i])*e)^exp_x(U(logs[i+1])*e));
    }
    f.flush();
    // Compose division by C_j^e with conversion to normal coordinates.
    for(I i=0;i<num;i++){
        I basis[32]{},a=power(trace_power(c,2*i+1),M-e);
        for(int j=0;j<n;j++)basis[j]=normal(mul(a,1u<<j));
        scales[i].init(basis);
    }
    double tab=double(std::clock())/CLOCKS_PER_SEC-start;
    vector<I> survivors;
    Count tests=0;
    int depth=0;
    alignas(64) static Rec data[block];
    alignas(64) static I keys[block];
    for(I from=1;from<=limit;from+=block){
        I end=min(limit+1,from+block);
        int live=end-from;
        for(int i=0;i<num&&live;i++) {
            tests+=live;
            depth=max(depth,i);
            if(!i){
                for(int j=0;j<live;++j){
                    I k=from+j,x=traces[k];
                    data[j]={k,mul(x,x),x,x};
                    keys[j]=f.key(scales[0](x));
                }
            }else{
                for(int j=0;j<live;++j){
                    auto [k,x2,v,w]=rec[j];
                    // C_{(u+2)t}=C_t^2 C_{ut}+C_{(u-2)t}.
                    I y=mul(x2,w)^v;
                    data[j]={k,x2,w,y};
                    keys[j]=f.key(scales[i](y));
                }
            }
            int z=0;
            for(int j=0;j<live;++j){
                rec[z]=data[j];
                z+=!f.probe(keys[j]);
            }
            live=z;
        }
        for(int j=0;j<live;++j)survivors.push_back(rec[j].k);
    }
    double scan=double(std::clock())/CLOCKS_PER_SEC-start-tab;
    printf("e=%u cap=%u bits=%d domain=%u tested=%llu depth=%d left=%zu",e,cap1,b,limit,tests,depth+1,survivors.size());
    for(I k:survivors)printf(" %u",3*k);
    printf("\n");fflush(stdout);
    fprintf(stderr,"times %.2fs %.2fs (%.3f ns/lift, %.2fs projected)\n",tab,scan,1e9*scan/limit,tab+scan*H/limit);
}
U rotate(U x,int m){
    U modulus=(1ull<<m)-1;
    U best=x%modulus;
    x=best;
    for(int i=1;i<m;i++){x=2*x%modulus;best=min(best,x);}
    return best;
}
// Non-Gold Kasami, Welch, Niho and their inverses, up to rotation.
set<I> restrictions(){
    set<I> list;
    auto add=[&](U x){
        U y=1;
        for(U b=M-2,z=x;b;b>>=1,z=z*z%M)if(b&1)y=y*z%M;
        check(y*x%M==1);
        list.insert(rotate(x,31));list.insert(rotate(y,31));
    };
    for(int i=2;i<=15;i++)add((1ull<<(2*i))-(1ull<<i)+1);
    add((1u<<15)+3);
    add((1u<<15)+(1u<<23)-1);
    check(list.size()==32);
    return list;
}
int main(int argc,char**argv){
    check(argc<=3);
    I lo=argc>1?atoi(argv[1]):1,hi=argc>2?atoi(argv[2]):32;
    check(1<=lo&&lo<=hi&&hi<=32);
    double start=double(std::clock())/CLOCKS_PER_SEC;
    c=generator();check(c==24);basis();prepare();
    I limit=H;
    traces.resize(limit+1);
    traces[1]=trace_power(c,3);
    for(I i=2;i<=limit;++i)traces[i]=mul(traces[1],traces[i-1])^traces[i-2];
    fprintf(stderr,"prep %.2fs c=%u\n",double(std::clock())/CLOCKS_PER_SEC-start,c);
    I idx=0;
    for(I e:restrictions()){
        idx++; if(idx<lo||idx>hi)continue;
        trial<4>(e,1<<27,limit);
    }
}
