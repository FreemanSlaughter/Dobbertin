// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Higher fractional shifts. Compile with g++ -std=c++20 -O3.
// The field arithmetic follows projective/verify.cpp. All field
// polynomials and collision rows are rechecked once before use.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <numeric>
#include <unordered_map>
#include <vector>
#include <iostream>
#include <fstream>
#include <string>
#include <bit>
using namespace std;
using I=long long;
using U=uint64_t;

int N;
using Vect=array<int,7>;
using Mat=array<Vect,7>;
using Z=array<int,8>;
struct Poly{Vect c,adj; int norm;};
struct Test{int j,s,t,k;};
vector<Test> tests;
struct Case{Z v;int a,b;I bound,product,index;};
vector<Case> pairs_;
vector<Poly> polys;
int coeff(const Vect&v,int i,int j){return j<i?2*v[N+j-i]:v[j-i];}
I det(const Mat&m,int r,int set){
 if(r==N)return 1;
 const int whole=set; I ans=0,s=1;
 while(set){
   int i=countr_zero(unsigned(set));
   ans+=s*m[r][i]*det(m,r+1,whole^(1<<i));
   s=-s;set&=set-1;
 }
 return ans;
}
Vect mult(const Vect&a,const Vect&b){
 Vect z{};
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)z[j]+=a[i]*coeff(b,i,j);
 return z;
}
void generate(Vect v,int r,int B,int L){
 if(r==N){
   Mat m{};for(int i=0;i<N;i++)for(int j=0;j<N;j++)m[i][j]=coeff(v,i,j);
   I norm=det(m,0,(1<<N)-1);
   Vect adj{};
   for(int j=0;j<N;j++){
    Mat w=m;
    w[j]={};w[j][0]=1;
    adj[j]=det(w,0,(1<<N)-1);
   }
   auto u=mult(v,adj);assert(u[0]==norm);for(int j=1;j<N;j++)assert(!u[j]);
   polys.push_back({v,adj,int(norm)});
   return;
 }
 for(int j=r?-B:1;j<=B;j+=r?1:2)if(abs(j)<=L){
   v[r]=j;generate(v,r+1,B,L-abs(j));
 }
}
// One representative of each simultaneous rotation of the two index sets.
void build_tests(){
 int mask=(1<<N)-1;
 auto rot=[&](int s){return ((s<<1)&mask)|(s>>(N-1));};
 for(int j=1;2*j<=N;j++)for(int s=1;s<=mask;s++)if(popcount(unsigned(s))==j)
 for(int t=1;t<=mask;t++)if(popcount(unsigned(t))==j){
  int u=s,v=t,k=0;bool take=true;
  do{u=rot(u);v=rot(v);k++;if(pair(u,v)<pair(s,t))take=false;}while(u!=s||v!=t);
  if(take)tests.push_back({j,s,t,k});
 }
}
I minor_of(const Vect&v,int n,int j,int s,int t){
 auto first=[](int y){return countr_zero(unsigned(y));};
 int i1=first(s),k1=first(t);
 I a=coeff(v,i1,k1);
 if(j==1)return a;
 s&=s-1;t&=t-1;
 int i2=first(s),k2=first(t);
 I b=coeff(v,i1,k2),d=coeff(v,i2,k1),e=coeff(v,i2,k2);
 assert((a*e-b*d)%n==0);if(j==2)return (a*e-b*d)/n;
 assert(j==3);
 int i3=first(s&(s-1)),k3=first(t&(t-1));
 I c=coeff(v,i1,k3),f=coeff(v,i2,k3);
 I g=coeff(v,i3,k1),h=coeff(v,i3,k2),l=coeff(v,i3,k3);
 assert((b*f-c*e)%n==0 && (c*d-a*f)%n==0);
 I r=(a*e-b*d)/n*l+(b*f-c*e)/n*g+(c*d-a*f)/n*h;
 assert(r%n==0);return r/n;
}
// Half the complementary minor sum, after removing the common row index.
I bound(const Vect&x,const Vect&y,int p,int q, I &index){
 I score=2*abs(I(p)*q), g=gcd(p,q);
 for(auto[j,s,t,k]:tests){
  I a=minor_of(x,q,j,s,t),b=minor_of(y,p,j,t,s);
  score+=(2*j==N?1:2)*k*abs(a*b);
  if(g>1)g=gcd(g,gcd(a,b));
 }
 assert(score%(2*g*g)==0);
 index=g;return score/(2*g*g);
}
Z reduced(const Vect&x,int norm){
 int g=abs(norm);for(int v:x)g=gcd(g,v);if(norm<0)g=-g;
 Z a{};a[N]=norm/g;
 for(int i=0;i<N;i++)a[i]=x[i]/g;
 return a;
}
bool standard(const Z&z){
 if(z[N]!=1)return false;
 Vect a{};for(int i=0;i<N;i++)a[i]=z[i];
 int j=10000;
 for(int i=0;i<N;i++){
  int v=a[i]-(i==0);if(v)j=min(j,i+N*countr_zero(unsigned(v)));
 }
 Vect t{};t[0]=1;
 if(N%2==0){
   auto w=t;w[N/2]+=3;if(w==a)return true;
   if(N%4==0){w=t;w[N/4]++;w[N/2]--;if(w==a)return true;}
 }
 if(j==10000)return false;
 assert(j/N<30);if(j/N<30){
   auto w=t;w[j%N]+=1<<(j/N);
   if(w==a)return true;
   if(2*j/N<30){w=t;w[j%N]-=1<<(j/N);w[2*j%N]+=1<<(2*j/N);
    if(w==a)return true;}
 }
 return false;
}
// Canonical ratio keys are reduced power-basis coefficients and positive denominator.
void census(int B,int L){
 generate({},0,B,L);build_tests();
 cerr<<"N "<<N<<" B "<<B<<" L "<<L<<" polynomials "<<polys.size()<<" tests "<<tests.size()<<"\n";
 pairs_.reserve(polys.size()*polys.size());
 for(int i=0;i<int(polys.size());i++)for(int j=0;j<i;j++){
   auto&p=polys[i];auto&q=polys[j];
   auto x=mult(p.c,q.adj),y=mult(q.c,p.adj);
   bool irrational=false;
   for(int k=1;k<N;k++)if(x[k])irrational=true;
   if(!irrational)continue;
   I index=1,m=bound(x,y,p.norm,q.norm,index);
   for(int s:{1,-1}){
     Z a=reduced(x,q.norm*s),b=reduced(y,p.norm*s);
     pairs_.push_back({min(a,b),i,s*(j+1),m,standard(a)||standard(b)?0:1,index});
   }
 }
 auto comp=[](const Case&a,const Case&b){return a.v!=b.v?a.v<b.v:pair(a.a,a.b)<pair(b.a,b.b);};
 sort(pairs_.begin(),pairs_.end(),comp);
 size_t count=0,good=0;
 for(size_t j=0;j<pairs_.size();j++){
   auto&r=pairs_[j];
   if(j&&r.v==pairs_[j-1].v){assert(r.bound==pairs_[j-1].bound);continue;}
   if(!r.product){good++;continue;}
   assert(r.bound>=2);pairs_[count++]=r;
 }
 pairs_.resize(count);
 cerr<<"Standard "<<good<<" other "<<count<<endl;
}

array<bool,343> nineok{};
int digit3(int x,int i){return (x/(i==0?1:i==1?7:49))%7;}
int field343(int x,int y){
 int z[3]={};
 for(int i=0;i<3;i++) for(int j=0;j<3;j++)
  z[(i+j)%3]+=digit3(x,i)*digit3(y,j)*(i+j>=3?(N==3?2:4):1);
 return z[0]%7+7*(z[1]%7)+49*(z[2]%7);
}
int ninecoef(const Vect&x,int sign=1){
 int z[3]={};
 for(int i=0;i<N;i++)z[i%3]+=sign*x[i]*(i>=3?4:1);
 int v=0;for(int i=2;i>=0;i--)v=v*7+(z[i]%7+7)%7;
 return v;
}
array<int,343> inverse9{};
void nine(){
 if(N==3||N==6){
   int f[7]={1,2,4,3,6,7,5};
   for(int i=1;i<343;i++)for(int j=1;j<343;j++)if(field343(i,j)==1)inverse9[i]=j;
   vector<int> ids(1<<18,-1);
   int found=0;
   for(int e=0;e<343;e++){
     assert(!e||inverse9[e]);
     int points[343]{},slopes[343][3]{};
     for(int i=0;i<343;i++){
       int t=field343(i,e);
       for(int h=0;h<3;h++){
         int a=digit3(i,h),b=digit3(t,h);
         points[i]=64*points[i]+8*f[a]+f[b];
         slopes[i][h]=(b-a+7)%7;
       }
     }
     for(int i=1;i<343&&!nineok[e];i++)for(int j=0;j<i;j++){
        bool ok=true;
        for(int h=0;h<3;h++)if(slopes[i][h]==slopes[j][h])ok=false;
        if(!ok)continue;
        int s=points[i]^points[j];
        if(ids[s]==e){nineok[e]=true;found++;break;}
        ids[s]=e;
     }
   }
   assert(found==288);cerr<<"n=9 triple certificates "<<found<<" / 343\n";
   size_t y=0;
   for(auto&r:pairs_){
    int a=ninecoef(polys[r.a].c),b=ninecoef(polys[abs(r.b)-1].c,r.b>0?1:-1);
    if((a&&!b&&nineok[0])|| (b&&nineok[field343(a,inverse9[b])])){r.product=3;y++;}
   }
   cerr<<"Factor 3 for "<<y<<" ratios\n";
 }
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
                      {19,19,39},{23,23,33},{25,5,9},{27,3,39},{29,29,5},{31,31,9},{37,37,63},{41,41,9},{43,43,89}};

using XY=pair<U,U>;
using Table=unordered_map<I,XY>;
map<int,Table> records;

// Does this projection degree avoid every large-prime obstruction?
bool avoids(int d){
    int target=max(0,2-int(countr_zero(unsigned(N))));
    auto passes=[&](int p){
        if(p<max(5,N))return true;
        int a=2,r=1;
        while(a!=1){a=2*a%p;r++;}
        return int(countr_zero(unsigned(r)))==target;
    };
    for(int p=3;p*p<=d;p+=2)if(d%p==0){
        if(!passes(p))return false;
        while(d%p==0)d/=p;
    }
    return passes(d);
}
void box(int order,int B,int L) {
 N=order;
 polys.clear();pairs_.clear();tests.clear();nineok.fill(false);
 census(B,L);
 nine();
 size_t avoid=0,both=0;
 for(auto &r:pairs_){
    int x=abs(polys[r.a].norm), y=abs(polys[abs(r.b)-1].norm);
    if(avoids(x/r.index)&&avoids(y/r.index)){avoid++;if(r.product==1)both++;}
 }
 cerr<<"Order test inconclusive "<<avoid<<", also no initial factor "<<both<<endl;
 for(auto S:stages){
    int n=S.n,p=S.p;
    if(gcd(n,N)>1)continue;
    Table& rows=records[n];
    Field F(n,S.tail);
    I M=F.m;
    vector<I> spec,inv;
    for(auto&P:polys){
       I v=0;
       for(int k=0;k<N;k++)v+=(I(1)<<((k*inverse(N,n))%n))*P.c[k];
       v=(v%M+M)%M;
       spec.push_back(v);
       inv.push_back(inverse(v,M));
    }
    unordered_map<I,bool> status;
    auto supports=[&](I e,I&want){
      if(!e||e==1)return false;
      I key=rotate_min(e,n);
      if(!want||key<want)want=key;
      auto it=rows.find(key);
      if(it==rows.end())return false;
      auto [u,v]=it->second;
      if(!u)return false;
      if(gcd(e-1,M)==1)return true;
      if(!status.count(e))status[e]=F.regular(e,u,v);
      return status.at(e);
    };
    auto works=[&](const Case&r,I&want){
       int j=abs(r.b)-1;
       I ib=inv[j],ia=inv[r.a],v=spec[r.a];
       if(r.b<0)v=M-v;
       return (ib&&supports(v?mulmod(v,ib,M):M,want))||
              (ia&&supports(spec[j]?mulmod(spec[j],r.b<0?M-ia:ia,M):M,want));
    };
    for(auto&r:pairs_){
      if(r.product%p==0)continue;
      I want=0;
      if(works(r,want))r.product*=p;
    }
    pairs_.erase(remove_if(pairs_.begin(),pairs_.end(),[](const Case&r){return r.product>=r.bound;}),pairs_.end());
    cerr<<"n="<<n<<" remaining "<<pairs_.size()<<"\n";
    if(pairs_.size()<=3)for(auto&r:pairs_){
       cerr<<"Residual P=";
       for(int i=0;i<N;i++)cerr<<polys[r.a].c[i]<<' ';
       cerr<<"Q=";
       for(int i=0;i<N;i++)cerr<<polys[abs(r.b)-1].c[i]*(r.b>0?1:-1)<<' ';
       cerr<<"product "<<r.product<<" target "<<r.bound<<endl;
    }
    if(pairs_.empty())break;
 }

 if(!pairs_.empty()){
   cerr<<"Uncertified: "<<pairs_.size()<<" at order "<<N<<"\n";
   for(int j=0;j<min(3,int(pairs_.size()));j++){
     auto&r=pairs_[j];for(int v:r.v)cerr<<v<<" ";cerr<<r.product<<" / "<<r.bound<<"\n";
   }
   exit(2);
 }
}
int main(int argc,char**argv) {
#ifdef NDEBUG
 return 3;
#endif
 int n;I d,x,y;
 while(scanf("%d,%lld,%lld,%lld",&n,&d,&x,&y)==4){
  bool fresh=records[n].emplace(d,XY(x,y)).second;assert(fresh);
 }
 assert(feof(stdin));

 size_t count=0;
 for(auto S:stages) {
    Field F(S.n,S.tail);
    for(auto [e,xy]:records[S.n]){F.collision(e,xy.first,xy.second);count++;}
    for(int j=2;j*j<=S.p;j++)assert(S.p%j);
    int t=S.n;while(t%S.p==0)t/=S.p;
    assert(t==1&&S.p>2);
 }
 assert(records.size()==size(stages));
 cerr<<"Verified "<<count<<" derivative certificates\n";
 if(argc==4){
    int order=atoi(argv[1]),B=atoi(argv[2]),L=atoi(argv[3]);
    assert(order>=3&&order<=7&&B>0&&L>0);
    assert(B<=(order==3?9:order==4?3:order==5?2:1));
    box(order,B,L);
 } else {
    assert(argc==1);
    box(3,8,24);
    box(4,3,12);
    box(5,2,5);
    box(6,1,6);
    box(7,1,3);
 }
 cerr<<"All classes certified.\n";
}
