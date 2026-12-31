#include <vector>
#include <cstdint>
#include <cassert>
#include <iostream>
#include <array>
#include <bit>
#include <algorithm>
#include <immintrin.h>
using namespace std;
using U=uint32_t;
using L=uint64_t;
struct F {
  U n,rem,q,mask;
  U clhi;
  F(U n,U f):n(n),rem(f^(1u<<n)),q(1u<<n),mask(q-1) {
    clhi=std::bit_width(rem)-1;
  }
  L cl(U a,U b) const {
    auto x=_mm_cvtsi32_si128(a),y=_mm_cvtsi32_si128(b);
    return _mm_cvtsi128_si64(_mm_clmulepi64_si128(x,y,0));
  }
  U mul(U a,U b) const {
    L z=cl(a,b);
    while(z>>n)z=(z & mask)^cl(z>>n,rem);
    return z;
  }
  U power(U a,U k) const {
    U t=1;
    while(k) {
      if(k%2)t=mul(t,a);
      k/=2;
      a=mul(a,a);
    }
    return t;
  }
};
struct Lin {
  U q[4][256]{};
  Lin()=default;
  Lin(F f,U power){
    for(U i=0;i<f.n;i++){
      U y=f.power(1u<<i,power);
      for(U j=0;j<256;j++)if((j>>(i%8))&1)q[i/8][j]^=y;
    }
  }
  U operator()(U x) const {
    return q[0][x&255]^q[1][(x>>8)&255]^q[2][(x>>16)&255]^q[3][(x>>24)&255];
  }
};
void check(U n,U f,U d){
  F fld(n,f);
  U l=1;
  while((3*l)%n!=1)l++;
  Lin sigma(fld,1u<<l),sigma2(fld,1u<<(2*l%n));
  vector<U> acc(fld.q);
  constexpr size_t K=8192;
  array<U,K> a,u,pre;
  U t1=0,t2=0,coll=0;
  for(U pass=0;pass<2;pass++){
    for (U start=2;start<fld.q;start+=2*K){
      U count=min((fld.q-start)/2,(U)K),r=1;
      for(U i=0;i<count;i++){
        U x=start+2*i;
        a[i]=fld.mul(x,x^1);
        pre[i]=r;
        r=fld.mul(r,a[i]);
      }
      r=fld.power(r,fld.q-2);
      for(U i=count;i-->0;){
        u[i]=fld.mul(r,pre[i]);
        r=fld.mul(r,a[i]);
      }
      assert(r==1);
      for(U i=0;i<count;i++){
        U x=start+2*i,s=sigma(x),z=sigma2(x),iv=u[i],h=a[i];
        U R=fld.mul(fld.mul(x,s)^fld.mul(x^s^1,z),sigma2(iv));
        if(i<3)assert(R==(fld.power(x,d)^fld.power(x^1,d)));
        if(!pass) {
          acc[R]^=h;
        } else {
          U L=acc[R]^h;
          if(L!=0) {
            U base=fld.mul(iv,iv),sq=fld.mul(h,h);
            U pow4=fld.mul(base,base);
            U A=fld.mul(1^h^sq^fld.mul(sq,sq),fld.mul(base,pow4));
            U B=fld.mul(base,fld.mul(pow4,pow4));
            t1^=fld.mul(L,A);
            t2^=fld.mul(L,B);
            coll++;
          }
        }
      }
    }
  }
  cout<<n<<" "<<t1<<" "<<t2<<" "<<coll<<endl;
  if(n>=4) {
    assert(t1==0||t1==1); assert(t2==0||t2==1);
    if(n==5)assert(!coll);
  }
  if(n>=26) {
    assert(t1==1);
    assert(t2==(n==28));
  }
}
int main(){
#ifdef NDEBUG
  return 2;
#endif
  U n,f,d;
  while(cin>>n>>f>>d) {
    if (n<2 || n>28 || n%3==0 || (f>>n)!=1 || !(f&1)) return 2;
    check(n,f,d);
  }
  return cin.eof() ? 0 : 2;
}
