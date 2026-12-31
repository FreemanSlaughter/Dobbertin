// Enumerate low binary-weight pairs by two independent cyclic rotations.
// Compile C++20 without NDEBUG. No finite-field computations are needed.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <set>
#include <string_view>
#include <vector>
using U = std::uint64_t;
using Wide = __uint128_t;

struct FieldSize {
    int n, k;
    U M;
    explicit FieldSize(int degree): n(degree), k(degree/2), M((U(1)<<degree)-1) {}
    U multiply(U a, U b) const {
        Wide t = Wide(a)*b;
        U x = (U(t)&M) + U(t>>n);
        return x>=M ? x-M : x;
    }
    U inverse(U x) const {
        // Extended gcd using coefficients reduced modulo M.
        U a=M, b=x, r=0, s=1;
        while (b) {
            U t=a%b, u=(r+M-multiply(a/b,s))%M;
            a=b; b=t; r=s; s=u;
        }
        assert(a==1 && multiply(x,r)==1);
        return r;
    }
    U low(U x) const {
        U y=x;
        for(int i=1;i<n;i++){
            x=((x<<1)&M)|(x>>(n-1));
            y=std::min(y,x);
        }
        return y;
    }
    // At length u the prefix agrees with periodic repetition of its
    // longest Lyndon prefix, of length p. The first bit is always zero.
    template<class Callback>
    void necklaces(int cutoff, Callback process) const {
        auto visit = [&](auto& self, U v, int u, int p, int w)->void {
            if (u==n) {
                if (p==n) process(v,w);
                return;
            }
            int next=(v>>(p-1))&1;
            if(w+next<=cutoff) self(self, (v<<1)|next,u+1,p,w+next);
            if(!next && w<cutoff) self(self,(v<<1)|1,u+1,u+1,w+1);
        };
        visit(visit,0,1,1,0);
    }
    struct Mask { U x; int w; };
    void run() const {
        std::vector<Mask> tests;
        necklaces(4,[&](U x,int w){tests.push_back({x,w});});
        auto cmp=[](const Mask &a,const Mask &b){
            return a.w!=b.w ? a.w<b.w : a.x>b.x;
        };
        std::sort(tests.begin(),tests.end(),cmp);
        U total=0;
        std::set<U> pass;
        necklaces(n,[&](U d,int){
            ++total;
            bool tie=false;
            for(auto [j,w]:tests) {
                int b=std::popcount(multiply(j,d));
                if (b<k+1+w) continue;
                if (b>k+1+w || tie) return;
                tie=true;
            }
            pass.insert(d);
        });
        assert(total*n==M-1);
        std::vector<Mask> short_masks;
        necklaces(k/2,[&](U x,int w){short_masks.push_back({x,w});});
        std::sort(short_masks.begin(),short_masks.end(),cmp);
        U complete=0, larger=0, nonunit=0, units=0, last_d=0,last_j=0;
        std::set<U> high;
        for(U d:pass) {
            if(std::gcd(d,M)!=1) continue;
            U inv=low(inverse(d));
            if(!pass.contains(inv) || inv<d) continue;
            complete+=1+(inv!=d);
            U hit=0;
            bool bad=false;
            for(int flip=0;flip<2&&!bad;flip++) {
                U a= flip ? inv : d;
                for(auto [j,w]:short_masks) {
                    U e=M-multiply(a,j);
                    int cost=std::popcount(e)+w;
                    if(cost>k) continue;
                    if(cost<k) { bad=true; break; }
                    U candidate= flip ? low(e) : j;
                    if(hit && hit!=candidate){ bad=true; break; }
                    hit=candidate;
                }
            }
            if(bad) continue;
            if(!hit) {high.insert(d); high.insert(inv); larger+=1+(inv!=d);}
            else if(std::gcd(hit,M)>1) ++nonunit;
            else {++units; last_d=d; last_j=hit;}
        }
        assert(high.size()==larger);
        assert(units<=1);
        std::cout<<n<<','<<total<<','<<pass.size()<<','<<complete<<','
                 <<short_masks.size()<<','<<larger<<','<<nonunit<<','<<units<<','
                 <<last_d<<','<<last_j<<std::endl;
    }
};

int main(int argc, char** argv) {
#ifdef NDEBUG
    return 2;
#endif
    if(argc>2 || (argc==2 && std::string_view(argv[1])!="--extended")) return 2;
    std::cout<<"n,necklaces,pass4,inverse_closed,short_masks,high,single_nonunit,single_unit,d,j\n";
    for(int n:{17,19,23,29,31,37}) {
        if(n==37 && argc==1) break;
        FieldSize(n).run();
    }
}
