// Independent prefix and suffix verification of the binary weight sieve.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <omp.h>

using U = std::uint64_t;
using W = __uint128_t;
#ifndef SUFFIX
#define SUFFIX 12
#endif
#ifndef WINDOW
#define WINDOW 7
#endif
constexpr int S=SUFFIX, D=WINDOW;
static_assert(8<=S && S<=14 && D>=3 && D<=8);
constexpr int size=1<<S, blocks=size/128, bound=1<<D;
struct alignas(32) Bits { U a[blocks]; };
struct Split { Bits lo[2][S+D+2]; };
struct Filter {
    int multiplier, wt, width, mask, wrap;
    std::vector<Split> table;
    Filter(int j):multiplier(j),wt(std::popcount(unsigned(j))),
                  width(std::bit_width(unsigned(j-1))),mask((1<<width)-1),
                  wrap(std::min(8,j/2+1)),table((mask+1)*wrap) {
        for(int r=0;r<wrap;++r) for(int b=0;b<=mask;++b) {
            auto& data=table[r*(mask+1)+b];
            for(int i=0;i<size/2;i++) {
                const int v=b*size+r+(2*i+1)*j;
                const int c=v>>(S+width);
                const int count=std::popcount(unsigned(v&((size<<width)-1)));
                data.lo[c][count+1].a[i/64]|=U(1)<<(i%64);
            }
            for(auto &layer:data.lo)for(int t=1;t<=S+D+1;t++)
                for(int z=0;z<blocks;z++)layer[t].a[z]|=layer[t-1].a[z];
        }
    }
};
struct Seed {U x; int length,period;};
void seeds(std::vector<Seed>& v,int limit,U x=0,int length=1,int period=1) {
    if(length==limit){v.push_back({x,length,period});return;}
    const int b=(x>>(period-1))&1;
    seeds(v,limit,2*x+b,length+1,period);
    if(!b)seeds(v,limit,2*x+1,length+1,length+1);
}

struct Sieve {
    int n,k,m;
    U M;
    std::vector<Filter> filters;
    std::vector<U> hard;
    explicit Sieve(int n_):n(n_),k(n/2),m(n-S),M((U(1)<<n)-1) {
        for(int w=1;w<=4;w++)for(int j=1;j<bound;j+=2)
            if(std::popcount(unsigned(j))==w)filters.emplace_back(j);
        // One representative of each aperiodic weight-three and weight-four orbit.
        for (int a=1;a<n;a++)for(int b=a+1;b<n;b++)
            for(int c=b;c<n;c++) {
                U x=1|(U(1)<<a)|(U(1)<<b)|(U(1)<<c);
                if(x<bound)continue;
                if(low(x)==x && primitive(x))hard.push_back(x);
            }
        std::sort(hard.begin(),hard.end(),[](U a,U b){
            int wa=std::popcount(a),wb=std::popcount(b);
            return wa!=wb?wa<wb:a>b;
        });
    }
    U low(U x) const {
        U z=x;
        for(int i=1;i<n;i++) {
            x=x*2-((x>>(n-1))*M);
            if(x<z)z=x;
        }
        return z;
    }
    bool primitive(U x) const {
        for(int i=1;i<n;i++)if(n%i==0 && x% (M/((U(1)<<i)-1))==0)return false;
        return true;
    }
    U mul(U x,U y) const {
        W v=W(x)*y;
        U t=(U(v)&M)+U(v>>n);
        return t>=M?t-M:t;
    }
    bool accept(U d) const {
        for(int a=k;a>=D;a--) {
            const U rot=((d<<a)&M)|(d>>(n-a));
            const U z=d+rot;
            if(std::popcount((z&M)+(z>>n))>k+2)return false;
        }
        if(low(d)!=d)return false;
        // Full scalar recheck of all short filters, including skipped rows.
        for(const auto& f:filters)
            if(std::popcount(mul(d,f.multiplier))>k+f.wt)return false;
        for(U a:hard)
            if(std::popcount(mul(d,a))>k+std::popcount(a))return false;
        return std::gcd(d,M)==1;
    }

    inline void visit(U x,std::vector<U>& passed) const {
        Bits alive;
        for(U& b:alive.a)b=~U(0);
        for(const auto& f:filters) {
            const U prod=x*f.multiplier;
            const int r=prod>>m;
            if(r>=f.wrap) continue;
            const int width=f.width;
            const U top=(U(1)<<(m-width))-1;
            const U hi=(prod>>width)&top;
            if(hi==top)continue;
            const int t=k+f.wt+1;
            const int a=std::clamp(t-std::popcount(hi),0,S+D+1);
            const int b=std::clamp(t-std::popcount(hi+1),0,S+D+1);
            if((a|b)==0)return;
            if(std::min(a,b)>S+width)continue;
            const auto& split=f.table[(r<<width)|(prod&f.mask)];
            U any=0;
            for(int z=0;z<blocks;z++) {
                any|=(alive.a[z]&=split.lo[0][a].a[z]|split.lo[1][b].a[z]);
            }
            if(!any)return;
        }
        for(int z=0;z<blocks;z++) {
            U u=alive.a[z];
            while(u) {
                U d=(x<<S)+128*z+2*std::countr_zero(u)+1;
                if(accept(d))passed.push_back(d);
                u&=u-1;
            }
        }
    }
    U extend(U x,int t,int p,std::vector<U>& passed) const {
        if(t==m){visit(x,passed);return 1;}
        const int b=(x>>(p-1))&1;
        U count=extend(2*x+b,t+1,p,passed);
        if(!b)count+=extend(2*x+1,t+1,t+1,passed);
        return count;
    }
    U inverse(U v) const {
        U g=v, m0=M, a=1, b=0;
        while(m0){
            const U t=g/m0;
            g%=m0;std::swap(g,m0);
            a=(a+M-mul(b,t))%M;std::swap(a,b);
        }
        assert(g==1 && mul(a,v)==1);
        return low(a);
    }
    static U primitive_words(int n) {
        U a=U(1)<<n;
        for(int k=1;k<n;k++) if(n%k==0)a-=primitive_words(k);
        return a;
    }
    void run() const {
        const auto begin=std::chrono::steady_clock::now();
        std::vector<Seed> jobs;
        seeds(jobs,std::min(16,m));
        std::vector<std::vector<U>> gather(jobs.size());
        unsigned long long prefixes=0;
        U need=0, progress=0, last=0;
        for(int j=1;j<=m;j++)need+=primitive_words(j)/j;
        #pragma omp parallel for schedule(dynamic) reduction(+:prefixes)
        for(std::size_t i=0;i<jobs.size();i++) {
            U step=extend(jobs[i].x,jobs[i].length,jobs[i].period,gather[i]);
            prefixes+=step;
            if(n>=41) {
                #pragma omp critical
                {
                    progress+=step;
                    U percent=progress*100/(need-1);
                    if(last<percent) {
                        const double t=std::chrono::duration<double>(
                              std::chrono::steady_clock::now()-begin).count();
                        std::cerr<<n<<' '<<percent<<"% "<<t<<"s\n";
                        last=percent;
                    }
                }
            }
        }
        assert(prefixes+1==need);
        std::vector<U> one,both;
        for(auto& v:gather)one.insert(one.end(),v.begin(),v.end());
        assert(std::is_sorted(one.begin(),one.end()));
        assert(std::adjacent_find(one.begin(),one.end())==one.end());
        for(U d:one)if(std::binary_search(one.begin(),one.end(),inverse(d)))both.push_back(d);
        std::cout<<n<<','<<primitive_words(n)/n<<','<<one.size()<<','<<both.size()<<'\n';
        for(U d:both)std::cout<<d<<'\n';
        const double elapsed=std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count();
        std::cerr<<n<<"   blocks "<<prefixes<<"   seconds "<<elapsed<<'\n';
    }
};
int main(int argc,char**argv) {
#ifdef NDEBUG
    return 2;
#endif
    if(argc!=2)return 2;
    int n=std::stoi(argv[1]);
    if(n<19||n%2==0||n>55||n<=S+D)return 2;
    Sieve{n}.run();
}
