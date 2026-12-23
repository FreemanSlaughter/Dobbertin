#include <cmath>
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <numeric>
#include <cstdio>
#include <random>
#include <set>
#include <string>
#include <vector>
using namespace std;
using I=int64_t;
using Z=__int128_t;
string dec(Z x){
    string s;
    do{s+=char('0'+x%10);x/=10;}while(x);
    reverse(s.begin(),s.end());return s;
}
I inverse(I a,I m){
    I r=m,v=0,w=1;
    while(a){
        I q=r/a;
        r-=q*a;swap(r,a); v-=q*w;swap(v,w);
    }
    assert(r==1);
    return (v%m+m)%m;
}
I rot(I d, int n) {
    I M=(I(1)<<n)-1,x=d;
    for(int i=1;i<n;i++){x=(x*2)%M;d=min(d,x);}
    return d;
}
struct Candidate{I d,a,b;int i;Z val;};
Candidate score(I d,int n){
    I M=(I(1)<<n)-1;
    Candidate best={d,d,1,0,Z(d)*d};
    for(int j=0;j<n;j++,d=2*d%M){
        I x=M,y=d,r=0,t=1;
        while(y){
            if(y%2 && t%2 && gcd(y,t)==1){
                Z val=Z(y)*abs(t)*max(y,abs(t));
                if(val<best.val)best={best.d,t<0?-y:y,abs(t),j,val};
            }
            I q=x/y;
            x-=q*y;swap(x,y);r-=q*t;swap(r,t);
        }
    }
    return best;
}
int main(){
   for(int n:{37,41,43,47}){
     mt19937_64 rng(20260608+n);
     I M=(I(1)<<n)-1;
     set<I> seen;
     vector<Candidate> v;
     for(int j=0;j<30000;){
        I x=I(rng()&M);
        if(gcd(x,M)!=1) continue;
        j++;
        I d=rot(x,n),iv=rot(inverse(x,M),n);
        if(d>iv)swap(d,iv);
        if(!seen.insert(d).second)continue;
        if(min({__builtin_popcountll(d),__builtin_popcountll(iv),
                n-__builtin_popcountll(d),n-__builtin_popcountll(iv)})<n/3)continue;
        v.push_back(score(d,n));
     }
     sort(v.begin(),v.end(),[](auto l, auto r){return l.val!=r.val?l.val>r.val:l.d<r.d;});
     fprintf(stderr,"%d eligible=%zu top=%.5Lf threshold=0.35355\n",n,v.size(),(long double)v.front().val/(M*sqrtl(M)));
     for(int i=0;i<100;i++){
        auto a=v.at(i);
        printf("%d,%ld,%ld,%ld,%d,%s\n",n,a.d,a.a,a.b,a.i,dec(a.val).c_str());
     }
   }
}
