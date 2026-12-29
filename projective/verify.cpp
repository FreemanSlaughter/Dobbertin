// C++17. Independent checker of derivative pairs and the intrinsic height census.
// g++ -std=c++17 -O3 verify.cpp -o verify
// xz -dc witnesses.csv.xz | ./verify
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <unordered_map>
#include <utility>
#include <vector>
using I = std::int64_t;
using U = std::uint64_t;
using std::gcd;
using std::abs;

constexpr int H=1024;
struct Pair{int a,b,c,d;I bound,product;};

bool is_standard(int a,int b,int c,int d) {
    // Check both possible orientations against all irrational entries in
    // the quadratic number-field test.
    for (int orient=0;orient<2;++orient) {
        auto test=[&](I r,I s){return a==c*r+2*d*s && b==c*s+d*r;};
        if (test(1,3)) return true;
        // In a primitive pair a match in this orientation forces Q a unit.
        // Then either orientation is covered by taking at most H in the
        // powers of two in the irrational coefficients.
        for(I j=1;j<=H;j*=2)
            if(test(1,j)||test(1+2*j*j,-j))return true;
        std::swap(a,c);std::swap(b,d);
    }
    return false;
}

std::vector<Pair> enumerate(){
    std::vector<Pair> pairs;
    I good=0;
    for(int c=1;c*c<2*H;c+=2)for(int d=-c/2;d<=c/2;++d) {
        int C=c*c-2*d*d;
        if(C>H)continue;
        // C*a = c*E - 2*d*D, and c*b = a*d - D.
        int ma=H*(c+2*abs(d))/C;
        for(int a=-ma;a<=ma;++a)if(a%2!=0)
          for(int b=(a*d-H)/c-1; b*c<=a*d+H; ++b){
            I D=I(a)*d-I(b)*c;
            I E=I(a)*c-2*I(b)*d;
            I A=I(a)*a-2*I(b)*b;
            I h=std::max(E*E,2*D*D);
            if(!D||h>H*H||abs(A)<C)continue;
            if(abs(A)==C&&D*E<=0)continue;
            if(gcd(gcd(A,C),gcd(E,D))!=1)continue;
            assert(A*C==E*E-2*D*D);
            if(is_standard(a,b,c,d))++good;
            else{
                bool positive=A>0 ? a>0 : b>0;  // sign of a + b sqrt(2)
                I bound=positive ? (E*E+2*D*D)/2 : abs(A)*C+h;
                assert(bound>=2);
                pairs.push_back({a,b,c,d,bound,1});
            }
          }
    }
    std::printf("Standard %lld, remaining %zu\n",(long long)good,pairs.size());
    assert(good==16&&pairs.size()==3523020);
    return pairs;
}

I inverse(I a,I m) {
    if(gcd(a,m)!=1)return 0;
    I b=m,x=1,y=0;
    while(b){
        I t=a/b;
        std::swap(a-=t*b,b);
        std::swap(x-=t*y,y);
    }
    return (x%m+m)%m;
}
I mulmod(I a,I b,I m) {
    if(m<(I(1)<<31))return a*b%m;
    I z=0;
    while(b){
        if(b&1)z=(z+a)%m;
        a=(a+a)%m;b>>=1;
    }
    return z;
}
I rotate_min(I x,int n){
    I w=x;
    for(int j=1;j<n;++j){
        x=(x>>1)|((x&1)<<(n-1));
        w=std::min(w,x);
    }
    return w;
}

struct Field {
    int n; U m,mod;
    U mul(U x,U y)const{
        U z=0;
        while(y){
            if(y&1)z^=x;
            y>>=1;x<<=1;
            if(x>m)x^=mod;
        }
        return z;
    }
    U power(U x,U j)const{
        U z=1;
        while(j){
            if(j&1)z=mul(z,x);
            x=mul(x,x);j>>=1;
        }
        return z;
    }
    static int degree(U x){int d=-1;while(x){++d;x>>=1;}return d;}
    static U poly_gcd(U a,U b){
        while(b){
            while(degree(a)>=degree(b))a^=b<<(degree(a)-degree(b));
            std::swap(a,b);
        }
        return a;
    }
    Field(int n,U tail):n(n),m((U(1)<<n)-1),mod(m+1+tail){
        assert(tail<m&&(tail&1));
        U x=2;
        for(int i=1;i<=n;++i){
            x=mul(x,x);
            if(i<n && n%i==0)assert(poly_gcd(x^2,mod)==1);
        }
        assert(x==2);
    }
    bool regular(U e,U x,U y)const{
        // A change by an output Frobenius preserves the derivative equality,
        // but need not preserve the slope test. Check the unrotated exponent.
        U slope=power(x,e-1);
        return slope!=power(x^1,e-1)||slope!=power(y,e-1);
    }
    void collision(U d,U x,U y)const{
        assert(d>0&&d<=m&&x>=2&&x<=m&&y>=2&&y<=m&&(x^y)>1);
        assert((power(x,d)^power(x^1,d))==(power(y,d)^power(y^1,d)));
    }
};


struct Stage{int n,p,tail;};
const Stage stages[]={{7,7,3},{9,3,3},{11,11,5},{13,13,27},{17,17,9},
                      {19,19,39},{23,23,33},{25,5,9},{27,3,39},{29,29,5},{31,31,9},{37,37,63}};
int main(){
#ifdef NDEBUG
    std::fprintf(stderr,"Compile without -DNDEBUG\n");
    return 2;
#endif
    auto pairs=enumerate();
    using XY=std::pair<U,U>;
    std::map<int,std::unordered_map<I,XY>> rows;
    long long d,x,y;
    int n;
    while(std::scanf("%d,%lld,%lld,%lld",&n,&d,&x,&y)==4){
        bool fresh=rows[n].emplace(d,XY(x,y)).second;
        assert(fresh);
    }
    assert(std::feof(stdin));
    for(auto S:stages){
        n=S.n;
        int p=S.p;
        for(int j=2;j*j<=p;++j)assert(p%j);
        int t=n;
        while(t%p==0)t/=p;
        assert(t==1&&p%2==1&&p>=3);
        Field F(n,S.tail);
        auto& records=rows[n];
        for(auto [e,xy]:records)F.collision(e,xy.first,xy.second);
        std::unordered_map<I,bool> status;
        I M=F.m;
        I rho=I(1)<<((n+1)/2);
        auto spec=[&](I a,I b){return ((a+rho*b)%M+M)%M;};
        auto supports=[&](I e){
            if(!e||e==1)return false;
            I key=rotate_min(e,n);
            auto it=records.find(key);
            if(it==records.end())return false;
            auto [u,v]=it->second;
            if(gcd(e-1,M)==1)return true;
            if(!status.count(e))status[e]=F.regular(e,u,v);
            return status.at(e);
        };
        for(auto&r:pairs){
            if(r.product%p==0)continue;
            I a=spec(r.a,r.b),b=spec(r.c,r.d);
            I ib=inverse(b,M),ia=inverse(a,M);
            if((ib&&supports(a?mulmod(a,ib,M):M))||
               (ia&&supports(b?mulmod(b,ia,M):M)))r.product*=p;
        }
        auto end=std::remove_if(pairs.begin(),pairs.end(),
                       [](const Pair&r){return r.product>=r.bound;});
        pairs.erase(end,pairs.end());
        std::printf("n=%d rows=%zu remaining=%zu\n",n,records.size(),pairs.size());
        std::fflush(stdout);
        rows.erase(n);
    }
    for(auto r:pairs)std::fprintf(stderr,"%d %d %d %d %lld %lld\n",
        r.a,r.b,r.c,r.d,(long long)r.bound,(long long)r.product);
    assert(rows.empty());
    assert(pairs.empty());
    std::puts("Complete.");
}
