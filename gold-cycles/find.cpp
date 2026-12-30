// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Solve a fractional linear equation to locate collisions for norm shifts.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <iostream>
#include <map>
#include <numeric>
#include <string>
#include <vector>
using U=std::uint64_t;
using V=__uint128_t;
using I=unsigned;
void check(bool x){ if(!x) std::abort(); }
std::string decimal(V x){
    if(x<10)return std::string(1,char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}
inline V cl(U a,U b){
    return V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
}
template<I m,I tail>
struct Search {
    static constexpr I n=11*m,h=(1<<m)-1;
    static constexpr V M=(V(1)<<n)-1,N=M/h;
    V K[h];
    std::map<V,I> idx;
    I logs[h][h];
    V mul(V a,V b)const{
        V z=cl(a,b),t;
        if constexpr(n<64){
            t=z>>n;z&=M;
        }else{
            V w=cl(a>>64,b)^cl(a,b>>64);
            t=(z>>n)^(w>>(n-64))^(cl(a>>64,b>>64)<<(128-n));
            z=((w<<64)^z)&M;
            z^=cl(t>>64,tail)<<64;
        }
        z^=cl(t,tail);
        return (z&M)^cl(z>>n,tail);
    }
    V power(V x,V d)const{
        V y=1;
        while(d){
            if(d&1)y=mul(x,y);
            x=mul(x,x);d>>=1;
        }
        return y;
    }
    Search(){
        V x=2;
        while(power(x,N)==1)x++;
        V g=power(x,N);
        for(I i=0;i<h;i++){
            K[i]=i?mul(K[i-1],g):1;
            idx[K[i]]=i;
            for(I a=0;a<h;a++)logs[i][(i*a)%h]=a;
        }
        check(idx.size()==h&&mul(K[h-1],g)==1);
    }
    V D(V x,V d)const{return power(x,d)^power(x^1,d);}
    void solve(I b,const std::vector<I>& wanted){
        V B=V(1)<<b;
        std::vector<std::pair<V,V>> ans(h);
        I left=wanted.size();
        for(V z=2;z<128&&left;z++){
            if(idx.count(z))continue;
            std::vector<V> buckets(h*h);
            V lambda[n];
            lambda[0]=z;
            for(I i=1;i<n;i++){
                V x=lambda[i-1];
                for(I j=0;j<b;j++)x=mul(x,x);
                lambda[i]=x;
            }
            // Iterate all A,C in K^*, A!=C, using C/(A+C)=beta.
            for(I l=1;l<h&&left;l++){
                V beta[m];
                I ratio=idx.at((K[l]^1)) + h-l;
                for(I i=0;i<m;i++)beta[i]=K[(l*(1u<<((b*i)%m)))%h];
                for(I r=0;r<h&&left;r++){
                    // 1/(A+C)=K[r], F(X)=(beta X+beta+z K[r])/(X+beta).
                    V a=1,e=0,c=0,d=1;
                    for(I i=0;i<n;i++){
                        V y=beta[i%m],g=y^mul(lambda[i],K[(r*(1u<<((b*i)%m)))%h]);
                        V aa=mul(y,a)^mul(g,c),ee=mul(y,e)^mul(g,d);
                        c=a^mul(y,c);d=e^mul(y,d);
                        a=aa;e=ee;
                    }
                    if(a!=d||!c)continue;
                    V x=mul(e,power(c,M-1));
                    for(I i=1;i<n;i++)x=mul(x,x);
                    if(x<=1)continue;
                    I u=idx.at(power(x,N)),v=idx.at(power(x^1,N));
                    if(u==v)continue;
                    I j=logs[(u+h-v)%h][ratio%h];
                    if(!j||ans[j].first)continue;
                    I key=j*h+((v*j+r+h-l)%h);
                    V &old=buckets[key];
                    V D0=V(1)+B+N*j;
                    if(old&&(old^x)>1){
                        check(D(old,D0)==D(x,D0));
                        ans[j]={old,x};
                        left-=std::count(wanted.begin(),wanted.end(),j);
                    }else old=x;
                }
            }
        }
        check(!left);
        for(I j:wanted)
            std::cout<<n<<' '<<b<<' '<<j<<' '<<decimal(ans[j].first)<<' '<<decimal(ans[j].second)<<'\n';
    }
};
int main(){
    Search<5,71> small;
    Search<7,101> large;
    I n,b,a,k;
    while(std::cin>>n>>b>>k){
        std::vector<I> wanted;
        for(I i=0;i<k;i++){std::cin>>a;wanted.push_back(a);}
        if(n==55)small.solve(b,wanted);
        else {check(n==77);large.solve(b,wanted);}
    }
}
