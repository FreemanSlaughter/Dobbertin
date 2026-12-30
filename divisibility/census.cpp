// Walsh-divisibility sieve for odd n<=39. Uses binary necklaces.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <numeric>
#include <vector>
using U=std::uint64_t;
using V=__uint128_t;
int n,k;
U m;
std::array<std::vector<U>,10> low;
U canon(U x){
    U y=x;
    for(int i=1;i<n;i++){x=((x<<1)&m)|(x>>(n-1));y=std::min(y,x);}
    return y;
}
U inverse(U x){
    std::int64_t a=x,b=m,u=1,v=0;
    while(b){
        auto q=a/b;
        a-=q*b; std::swap(a,b);
        u-=q*v; std::swap(u,v);
    }
    return a==1?U((u+m)%m):0;
}
inline U mul(U a,U b){
    V h=V(a)*b;
    U y=(h&m)+(h>>n);
    return y>=m?y-m:y;
}
void visit(U d){
    for(int w=2;w<=k/2;w++)for(U a:low[w])
        if(std::popcount(mul(a,d))>k+w)return;
    U e=inverse(d);
    if(!e||canon(e)<d)return;
    assert(mul(d,e)==1);
    for(int w=1;w<=k/2;w++)for(U a:low[w]){
        if(std::popcount(mul(a,e))>k+w)return;
    }
    #pragma omp critical
    std::cout<<n<<" "<<d<<' '<<canon(e)<<'\n';
}
struct Prefix {int length,period; U x;};
std::vector<Prefix> batch;
void necklace(int t,int p,U x,bool gather,bool split=false){
    if(split&&t==18){
        batch.push_back({t,p,x});
        return;
    }
    if(std::popcount(x)>(gather?k/2:k+1))return;
    if(t==n){
        if(n%p==0&&x&&x<m){
            if(gather) low[std::popcount(x)].push_back(x);
            else visit(x);
        }
        return;
    }
    U bit=(x>>(p-1))&1;
    necklace(t+1,p,2*x+bit,gather,split);
    if(!bit&&std::popcount(x)<(gather?k/2:k+1))necklace(t+1,t+1,2*x+1,gather,split);
}
int main(int argc,char**argv){
    assert(argc==2);
    n=std::atoi(argv[1]);
    assert(n>=5&&n<=39&&(n&1));
    k=n/2; m=(U(1)<<n)-1;
    necklace(1,1,0,true);
    necklace(1,1,0,false,n>18);
    #pragma omp parallel for schedule(dynamic,1)
    for(int j=0;j<(int)batch.size();j++){
        auto [t,p,x]=batch[j];
        necklace(t,p,x,false);
    }
}
