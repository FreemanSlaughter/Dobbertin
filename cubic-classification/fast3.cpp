// Fast solver for the 3^9-dimensional cases using semilinear powering.
#include <bits/stdc++.h>
#include <immintrin.h>
using namespace std;
constexpr int N=19683, M=N/3, U=3*N, D=2*N, W=(D+63)/64;
using u64=uint64_t;
using u128=__uint128_t;
constexpr u64 mask=(u64(1)<<(D%64))-1;
int pow2(int k){
 int y=1,x=2;
 for(;k;k>>=1,x=int(1LL*x*x%U))if(k&1)y=int(1LL*y*x%U);
 return y;
}
// A polynomial of degree below 2N modulo X^(2N)+X^N+1.
// Elements used here are invariant under X -> X^-1.
struct R{
 array<u64,W> a{};
 static R e(int idx){
   R x{};
   auto toggle=[&](int r){x.a[r/64]^=u64(1)<<(r%64);};
   if(idx==0)toggle(0);
   else{
      int i=(idx-1)/2+1, j=(idx-1)%2;
      toggle(i+j*N);
      if(j==0){toggle(N-i);toggle(2*N-i);}
      else toggle(2*N-i);
   }
   return x;
 }
 bool bit(int r)const{return (a[r/64]>>(r%64))&1;}
 bool zero()const{for(auto x:a)if(x)return false;return true;}
 R& operator+=(const R& b){for(int i=0;i<W;i++) a[i]^=b.a[i];return *this;}
 R operator+(const R& b)const{R r=*this;r+=b;return r;}
 static R reduce(const u64* p){
   R r;
   // block 0 plus block 3.
   for(int i=0;i<W;i++){
     r.a[i]=p[i];
     if(i*64<N) r.a[i]^=(p[i+U/64]>>(U%64))^(p[i+U/64+1]<<(64-(U%64)));
   }
   // Add block 2 at shifts D and N.
   for(int i=0;i<W;i++){
     u64 t=(p[i+D/64]>>(D%64))^(p[i+D/64+1]<<(64-(D%64)));
     if(i*64>=N)t=0;else if((i+1)*64>N)t&=(u64(1)<<(N%64))-1;
     r.a[i]^=t;
     if((i+1)*64>N){
       u64 u=(p[i+N/64]>>(N%64))^(p[i+N/64+1]<<(64-(N%64)));
       if(i*64<N)u&=~((u64(1)<<(N%64))-1);
       r.a[i]^=u;
     }
   }
   r.a[W-1]&=mask;return r;
 }
 R operator*(const R& b)const{
   u64 p[2*W+2]={};
   for(int i=0;i<W;i++)if(a[i]){
      auto v=_mm_cvtsi64_si128(a[i]);
      for(int j=0;j<W;j++){
        u128 t=(u128)_mm_clmulepi64_si128(v,_mm_cvtsi64_si128(b.a[j]),0);
        p[i+j]^=u64(t);p[i+j+1]^=u64(t>>64);
      }
   }
   return reduce(p);
 }
 R F(int k)const{
   if(k%N==0)return *this;
   int d=pow2(k%N);
   u64 p[2*W+2]={};
   for(int i=0;i<W;i++){
     u64 u=a[i];
     while(u){
       int j=int(1LL*d*(64*i+__builtin_ctzll(u))%U);
       p[j/64]|=u64(1)<<(j%64);
       u&=u-1;
     }
   }
   return reduce(p);
 }
 R inverse()const{
   assert(!zero());
   int l=1; R r=*this;
   for(int k=std::bit_width(unsigned(N-1))-2;k>=0;k--){
      r=r*r.F(l); l*=2;
      if(((N-1)>>k)&1){r=r.F(1)*(*this);l++;}
   }
   r=r.F(1);
   assert((r*(*this)+R::e(0)).zero());
   return r;
 }
 void print()const{
   u64 bits[(N+63)/64]={};
   bits[0]=bit(0);
   for(int j=1;j<N;j++){
     int i=(j+1)/2+((j-1)%2)*N;
     if(bit(i))bits[j/64]^=u64(1)<<(j%64);
   }
   for(int j=(N-1)/64;j>=0;j--)printf("%016lx",bits[j]);
 }
};

// T(z)=c+sum_i a_i F^(k+iM)(z), F the squaring map.
// Composition is closed since the automorphism F^M has order three.
struct Map{
 int k=0;
 R a[3],c;
 R apply(const R& z)const{
   R r=c; for(int i=0;i<3;i++)if(!a[i].zero())r+=a[i]*z.F(k+M*i);
   return r;
 }
 Map compose(const Map& b)const{
   Map y{}; y.k=(k+b.k)%N;y.c=apply(b.c);
   for(int i=0;i<3;i++)if(!a[i].zero())for(int j=0;j<3;j++)if(!b.a[j].zero())
      y.a[(i+j)%3]+=a[i]*b.a[j].F(k+M*i);
   return y;
 }
};
int main(){
 int p,n,b,c;
 while(cin>>p>>n>>b>>c){
   assert(p==3&&n==N&&b==M);
   mt19937 rnd(99);
   auto start=clock();
   for(int trial=0;trial<128;trial++){
     int j=trial?2+rnd()%(N-2):0;
     R x=R::e(1);if(j)x+=R::e(j);
     R v=x.F(b),w=x.F(c);
     R target=x+v+w+x*(v+w)+v*w,inv=(x+v).inverse();
     Map t{};t.k=N-c;
     t.a[0]=((v+w)*inv).F(t.k);
     t.a[1]=((x+w)*inv).F(t.k);
     t.c=(target*inv).F(t.k);
     // Fixed points of the initial map solve the polar equation.
     // Power by ternary composition. T^M is affine over F_(2^M)
     // with linear part fixing 1 and x, so testing x^2 suffices.
     vector<Map> powers;
     for(int k=1;k<M;k*=3){
       powers.push_back(t);t=t.compose(t).compose(t);
     }
     R h=x.F(1),r=t.c,s=t.apply(h)+h+r,z{};
     if(!r.zero()){
       if(s.zero())continue;
       R g=r*s.inverse();
       if(!(g.F(M)+g).zero())continue;
       z=g*h;
     }
     assert((t.apply(z)+z).zero());
     // Sum the orbit of the T^M-fixed point under T. The orbit sum
     // has odd length M and is T-fixed. Each triple summation
     // works because affine maps preserve sums of odd length.
     for(const auto& f:powers){
        R y=f.apply(z);
        z+=y+f.apply(y);
     }
     assert((powers[0].apply(z)+z).zero());
     assert((target+(w+v)*z+(x+w)*z.F(b)+(x+v)*z.F(c)).zero());
     printf("%d,%d,%d,%d,%d,",p,n,b,c,j);z.print();puts("");fflush(stdout);
     cerr<<p<<" "<<n<<" "<<b<<" "<<c<<" trial "<<trial<<" took "<<(clock()-start)*1./CLOCKS_PER_SEC<<"\n";
     break;
   }
 }
}

