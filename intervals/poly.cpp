// g++ -std=c++20 -O3 -march=native poly.cpp -o poly
#include <algorithm>
#include <cassert>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <vector>
using U=std::uint64_t;
using V=__uint128_t;
using P=std::vector<U>;
inline V mul0(U a,U b){return (V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);}
int n;U tail,mask;
inline U mul(U x,U y){
 V p=mul0(x,y);
 V z=mul0(U(p>>n),tail)^(U(p)&mask);
 return (U(z)&mask)^U(mul0(U(z>>n),tail));
}
U powr(U x,U k){
 U r=1;while(k){if(k&1)r=mul(r,x);k>>=1;x=mul(x,x);}return r;
}
U inv(U x){assert(x);return powr(x,mask-1);}
U ht(U x){U h=x;for(int i=0;i<n/2;i++){h=mul(h,h);h=mul(h,h)^x;}return h;}
int degree(const P& x){return int(x.size())-1;}
void trim(P&x){while(!x.empty()&&!x.back())x.pop_back();}
void reduce(P&x,const P&f){
 int d=degree(f);U v=inv(f.back());
 for(int j=degree(x);j>=d;j--){
  U c=mul(v,x[j]); if(!c)continue;
  for(int i=0;i<d;i++)x[j-d+i]^=mul(f[i],c);
 }
 if(degree(x)>=d)x.resize(d);
 trim(x);
}
P gcd(P a,P b){
 while(!b.empty()){if(degree(b)==0)return P{1}; reduce(a,b);a.swap(b);}return a;
}
void split(P f,P&roots){
 int d=degree(f);
 if(d<1)return;
 U c=inv(f.back());for(U&x:f)x=mul(x,c);
 if(d==1){roots.push_back(f[0]);return;}
 if(d==2){U a=f[1],v=inv(a),u=mul(a,ht(mul(mul(v,v),f[0])));roots.push_back(u);roots.push_back(a^u);return;}
 for(int b=0;b<n;b++){
  P s={0,1ULL<<b};
  for(int i=1;i<n;i++){
   P v(std::max<size_t>(2,s.size()*2));
   for(int j=0;j<int(s.size());j++)v[2*j]=mul(s[j],s[j]);
   v[1]^=1ULL<<b;
   reduce(v,f);s.swap(v);
  }
  P g=gcd(f,s);
  if(degree(g)==0||degree(g)==d)continue;
  split(g,roots);
  if(!s.size())s.push_back(0);
  s[0]^=1;trim(s);
  split(gcd(f,s),roots);return;
 }
 assert(false);
}
P h(int m){
 P x={0},y={1}; // h_0=0, h_1=1, h_j=h_{j-1}+T*h_{j-2}.
 for(int i=2;i<=m;i++){
  P w=y;w.resize(std::max(y.size(),x.size()+1));
  for(int j=0;j<int(x.size());j++)w[j+1]^=x[j];
  x.swap(y); y.swap(w);trim(y);
 }
 return y;
}
P times(const P&x,const P&y){
 P z(x.size()+y.size()-1);
 for(int i=0;i<int(x.size());i++)if(x[i])
  for(int j=0;j<int(y.size());j++)z[i+j]^=y[j];
 return z;
}
P binpow(P a,int m){
 P z={1};
 for(int d=1;d<=m;d*=2){
  if(m&d)z=times(z,a);
  P b(a.size()*2-1);for(int i=0;i<int(a.size());i++)b[2*i]=a[i];
  a.swap(b);
 }
 return z;
}
U eval(const P&f,U x){U r=0;for(int j=degree(f);j>=0;j--)r=mul(r,x)^f[j];return r;}
U to_input(U z,int b){U a=powr(z,b);return mul(a,inv(a^powr(z^1,b)));}
bool solve(int n0,U f,int a,int b0,U&x,U&y){
 n=n0;tail=f;mask=(1ULL<<n)-1;
 int b=std::abs(b0);
 P l=binpow(h(a),b),r=binpow(h(b),a);
 if(b0<0){l=times(l,r);r=P(a*b+1);r.back()=1;}
 int d=std::max(degree(l),degree(r));
 l.resize(d+1);r.resize(d+1);
 std::vector<int> I,J;
 for(int i=0;i<d;i++){if(l[i])I.push_back(i);if(r[i])J.push_back(i);}
 for(U z=2;z<80;z+=2){
  U v=mul(z,z^1);
  U c=mul(eval(l,v),inv(eval(r,v)));
  P F(d+1);for(int i=0;i<=d;i++)F[i]=l[i]^(r[i]?c:0);
  U lead=F.back();assert(lead);
  U iv=lead==1?1:inv(lead);
  P w(2*d);w[1]=1;
  for(int t=0;t<n;t++){
   for(int i=d-1;i>=0;i--){w[2*i]=mul(w[i],w[i]);w[2*i+1]=0;}
   for(int j=d-2;j>=0;j--){
    U c0=w[j+d];if(!c0)continue;
    U u=lead==1?c0:mul(c0,iv);
    U v0=lead==1?mul(c0,c):c0;
    for(int k:I)w[j+k]^=u;
    for(int k:J)w[j+k]^=v0;
   }
  }
  w.resize(d);w[1]^=1;trim(w);
  P g=gcd(F,w);
  assert(degree(g)>=1);
  if(degree(g)<2)continue;
  P roots; split(g,roots);
  for(U u:roots){
   if(u==0||u==v)continue;
   U y0=ht(u); if(mul(y0,y0^1)!=u)continue;
   x=to_input(z,b);y=to_input(y0,b);
   if((x^y)>=2)return true;
  }
 }
 return false;
}
int main(){
 int a,b,n0;U tail0,x,y;
 while(scanf("%d %lu %d %d",&n0,&tail0,&a,&b)==4){
   if(!solve(n0,tail0,a,b,x,y))x=y=0;
   printf("%d,%d,%d,%lu,%lu\n",n0,a,b,x,y);
 }
}
