// Cyclic census, binary weights. No field tables needed.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
#include <chrono>
#include <omp.h>

using U = std::uint64_t;
using W = __uint128_t;
struct Prefix { U x; int length; int period; };
static void prefixes(std::vector<Prefix>& out,int stop,U x=0,int i=1,int p=1) {
    if (i==stop) {out.push_back({x,i,p}); return;}
    int b=(x>>(p-1))&1;
    prefixes(out,stop,2*x+b,i+1,p);
    if (!b) prefixes(out,stop,2*x+1,i+1,i+1);
}
// Binary words of least period n, grouped by rotation.
constexpr U primitive(int k) {
    U result=U(1)<<k;
    for(int j=1;j<k;++j)if(k%j==0)result-=primitive(j);
    return result;
}
template<int n> struct Run {
    static constexpr U M=(U(1)<<n)-1;
    static constexpr int k=n/2;
    std::vector<U> tests[5];
    static inline U mul(U a,U b) {
        const W w=W(a)*b;
        const U z=(U(w)&M)+U(w>>n);
        return z>=M?z-M:z;
    }
    static U low(U x) {
        U y=x;
        for(int i=1;i<n;++i) {
            x=((x<<1)&M)|(x>>(n-1));
            y=std::min(x,y);
        }
        return y;
    }
    static U inverse(U x) {
        U a=M,b=x,r=0,s=1;
        while(b) {
            U z=a%b,t=(r+M-mul(a/b,s))%M;
            a=b;b=z;r=s;s=t;
        }
        assert(a==1 && mul(x,r)==1);
        return low(r);
    }
    void masks(U x=0,int i=1,int p=1,int w=0) {
        if (i==n) {if(p==n) tests[w].push_back(x); return;}
        int b=(x>>(p-1))&1;
        if (w+b<=4) masks(2*x+b,i+1,p,w+b);
        if (!b && w<4) masks(2*x+1,i+1,i+1,w+1);
    }
    inline bool accept(U x) const {
        if (std::popcount(x)>k+1) return false;
        for (int i=k;i;--i) {
            const U rot=((x<<i)&M)|(x>>(n-i));
            const U s=rot+x;
            if (std::popcount((s&M)+(s>>n))>k+2) return false;
        }
        for(int w=3;w<=4;++w)
            for(U a:tests[w])
                if(std::popcount(mul(a,x))>k+w) return false;
        return std::gcd(x,M)==1;
    }
    U block(Prefix p,std::vector<U>& v) const {
        U total=0;
        U limit=(p.x+1)<<(n-p.length);
        U z=p.x;
        for(int i=p.length;i<n;++i)
            z=2*z+((z>>(p.period-1))&1);
        while(z<limit) {
            if(!(z&1)) {
                ++z;
                ++total;
                if (accept(z)) v.push_back(z);
            }
            ++z;
            int r=n-std::countr_zero(z);
            if (r<=p.length) break;
            for(int j=r;j<n;j*=2) z|=z>>j;
        }
        return total;
    }
    void run() {
        auto start=std::chrono::steady_clock::now();
        masks();
        for(int w=3;w<=4;w++)std::reverse(tests[w].begin(),tests[w].end());
        std::vector<Prefix> tasks;
        prefixes(tasks,16);
        unsigned long long total=0;
        std::vector<std::vector<U>> gather(tasks.size());
        #pragma omp parallel for schedule(dynamic) reduction(+:total)
        for(std::size_t i=0;i<tasks.size();++i)
            total+=block(tasks[i],gather[i]);
        assert(n*total==primitive(n));
        std::vector<U> one,two;
        for(auto &part:gather)one.insert(one.end(),part.begin(),part.end());
        assert(std::is_sorted(one.begin(),one.end()));
        assert(std::adjacent_find(one.begin(),one.end())==one.end());
        for(U d:one)if(std::binary_search(one.begin(),one.end(),inverse(d)))two.push_back(d);
        std::cout<<n<<','<<total<<','<<one.size()<<','<<two.size()<<'\n';
        for(U d:two)std::cout<<d<<'\n';
        std::cerr<<n<<" in "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<" seconds\n";
    }
};
int main(int argc,char**argv) {
#ifdef NDEBUG
    return 2;
#endif
    if(argc!=2)return 2;
    switch (std::stoi(argv[1])) {
#define CASE(N) case N:Run<N>().run();break
        CASE(19);CASE(21);CASE(23);CASE(25);CASE(27);CASE(29);CASE(31);
        CASE(33);CASE(35);CASE(37);CASE(39);CASE(41);CASE(43);CASE(45);
        CASE(47);CASE(49);CASE(51);CASE(53);
        default:return 2;
    }
}
