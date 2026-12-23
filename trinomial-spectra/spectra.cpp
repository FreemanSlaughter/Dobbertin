// Count generator-dependent kernels for trinomials, using normal basis orbits.
// g++ -O3 -march=native -std=c++20 -fopenmp spectra.cpp -o spectra
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <vector>
#ifdef NDEBUG
#error "Compile with assertions enabled"
#endif
using U = uint32_t;
using L = uint64_t;
using namespace std;

static inline L clmul(L a,L b) {
    return _mm_cvtsi128_si64(_mm_clmulepi64_si128(
            _mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
}
template<int n> struct Test {
    static_assert(7<=n && n<=31);
    static constexpr U size=1U<<n, mask=size-1;
    U p=0, normal=0;
    using Vec=array<U,n>;
    struct Map {
        static constexpr int k=(n+1)/2;
        static constexpr int b=1<<k;
        array<U,b> low{},high{};
        void init(const Vec& cols) {
            for(int i=1;i<b;i++){
                int j=countr_zero(unsigned(i)), r=i&(i-1);
                low[i]=low[r]^cols[j];
                high[i]=high[r]^(j+k<n?cols[j+k]:0U);
            }
        }
        inline U operator()(U x)const{return low[x&(b-1)]^high[x>>k];}
    } to_poly,to_normal;
    inline U mul(U a,U b)const{
        L r=clmul(a,b);
        r=(r&mask)^clmul(r>>n,p);
        r=(r&mask)^clmul(r>>n,p);
        assert(r<size);
        return U(r);
    }
    static inline U rot(U x,int i){
        return ((x<<i)&mask)|(x>>(n-i));
    }
    U inverse(U a)const{
        U b=size|p,x=1,y=0;
        while(a!=1){
            assert(a);
            if(a<b){swap(a,b);swap(x,y);}
            int s=countl_zero(b)-countl_zero(a);
            a^=b<<s;
            x^=y<<s;
        }
        assert(x<size);
        return x;
    }
    Test(){
        for(int j=2;j*j<=n;++j)assert(n%j);
        // n prime. No linear factor and X^(2^n)=X imply irreducibility.
        for(p=3;p<size;p+=2){
            if(popcount(p)%2)continue;
            assert(2*bit_width(p)<=n+1);
            U x=2;
            for(int i=0;i<n;i++)x=mul(x,x);
            if(x==2)break;
        }
        assert(p<size);
        Vec cols{},inv{};
        for(normal=2;normal<size;++normal){
            U x=normal;
            Vec pivot{},tags{};
            bool ok=true;
            for(int i=0;i<n;++i){
                cols[i]=x;
                U v=x, t=1U<<i;
                while(v){
                    int j=bit_width(v)-1;
                    if(!pivot[j]){pivot[j]=v;tags[j]=t;break;}
                    v^=pivot[j]; t^=tags[j];
                }
                if(!v){ok=false;break;}
                x=mul(x,x);
            }
            if(!ok)continue;
            for(int i=0;i<n;i++){
                U v=1U<<i,t=0;
                while(v){
                    int j=bit_width(v)-1;
                    v^=pivot[j];t^=tags[j];
                }
                inv[i]=t;
            }
            break;
        }
        assert(normal<size);
        to_poly.init(cols);to_normal.init(inv);
        for(int j=0;j<n;j++){
            U x=to_poly(1U<<j);
            assert(to_normal(x)==(1U<<j));
            assert(mul(x,x)==to_poly(rot(1U<<j,1)));
        }
        assert(to_normal(1)==mask);
    }
    struct Word{U v,inv;};
    vector<Word> reps;
    // Binary necklace recursion. Keep period n and even weight.
    void visit(int j,int per,U word){
        if(j==n){
            if(per==n && !(popcount(word)&1)){
                U x=to_poly(word), iv=inverse(x);
                assert(mul(x,iv)==1);
                reps.push_back({word,iv});
            }
            return;
        }
        U bit=j?((word>>(per-1))&1U):0;
        visit(j+1,per,(word<<1)|bit);
        if(!bit)visit(j+1,j+1,(word<<1)|1);
    }
    static U index(U z){
        assert(z && z<mask);
        // The minimum rotation ends in one. If two consecutive zeroes
        // occur it also starts with two zeroes.
        U cand=z&~(rot(z,1)|rot(z,2));
        if(!cand)cand=z;
        L twice=(L(z)<<n)|z;
        U best=mask;
        while(cand){
            U i=countr_zero(cand);
            best=min(best,U(twice>>i)&mask);
            cand&=cand-1;
        }
        assert((best&1)&&best<size/2);
        return best>>1;
    }
    using Counts=array<L,8>;
    Counts count(int a,int t)const{
        // Form V+V^sigma+...+V^(sigma^(t-1)) in polynomial coordinates.
        Vec col{};
        for(int j=0;j<n;j++){
            U z=0;
            for(int k=0;k<t;k++)z^=rot(1U<<j,(a*k)%n);
            col[j]=to_poly(z);
        }
        Map numerator; numerator.init(col);
        vector<unsigned char> hist(size/4);
        for(auto [v,iv]:reps){
            U y=to_normal(mul(numerator(v),iv));
            auto &r=hist[index(y)];
            assert(r<255);
            ++r;
        }
        Counts freq{};
        L sum=0;
        for(auto h:hist)if(h){
            assert(has_single_bit(U(h+1)));
            freq[bit_width(U(h))-1]+=n;
            sum+=n*h;
        }
        assert(sum==size/2-1);
        return freq;
    }
    int recip(int t)const{
        for(int j=1;j<n;j++)if((t*j)%n==1)return j;
        abort();
    }
    void run(){
        reps.reserve((size/2-1)/n);
        visit(0,1,0);
        assert(reps.size()*n==size/2-1);
        for(int t=3;t<n;t++){
            int u=recip(t),v=recip(n+1-t);
            if(t!=min({t,n+1-t,u,n+1-u,v,n+1-v}))continue;
            array<Counts,n> counts;
            #pragma omp parallel for num_threads(4) schedule(dynamic)
            for(int a=1;a<=n/2;a++)counts[a]=count(a,t);
            for(int a=1;a<=n/2;a++){
                printf("%d,%u,%u,%d,%d",n,p,normal,t,a);
                for(L x:counts[a])printf(",%lu",x);
                puts("");
                if(counts[a]!=counts[1])fprintf(stderr,"DIFFERENT n=%d t=%d a=%d\n",n,t,a);
            }
            fflush(stdout);
        }
    }
};
int main(){
    puts("n,p,normal,t,a,count1,count3,count7,count15,count31,count63,count127,count255");
    Test<7>().run();Test<11>().run();Test<13>().run();Test<17>().run();
    Test<19>().run();Test<23>().run();Test<29>().run();Test<31>().run();
}
