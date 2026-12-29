#include <memory>
#include <random>
// g++ -std=c++20 -O3 -march=native hunt.cpp -o hunt
// Pairs of unequal inputs x,y whose derivatives coincide for X^d.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <immintrin.h>
using U=std::uint64_t;
using V=__uint128_t;

inline V mul0(U a,U b){
 return (V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
}
struct Ring{
 int n;
 U tail,mask;
 static constexpr int B=12;
 U table[5][1<<B]{};
 U mul(U a,U b) const{
  V c=mul0(a,b);U hi=U(c>>n);U lo=U(c)&mask;
  U r=U(mul0(hi,tail))^lo;
  return (r&mask)^U(mul0(r>>n,tail));
 }
 U fr(U a,int b) const{
  while(b--)a=mul(a,a);
  return a;
 }
 U pow(U a,U d) const{
  if(d==0)return 1;
  U b=a;
  for(int i=62-std::countl_zero(d);i>=0;i--){
   b=mul(b,b);
   if((d>>i)&1)b=mul(b,a);
  }
  return b;
 }
 U delta(U a,U d) const{return pow(a,d)^pow(a^1,d);}
 Ring(int degree,U f) : n(degree),tail(f),mask((U(1)<<n)-1){
  assert(n<56&&n>=3&&f<U(1)<<std::min(8,n));
  // The traces obtained by applying a suitable linear functional to
  // the sequence of conjugates form an invertible normal encoding.
  std::mt19937_64 randnum(1234);
  while(true){
   U w=randnum();
   U basis[64]{},trans[64]{};
   int j=0;
   for(;j<n;j++){
    U x=U(1)<<j,z=0;
    for(int i=0;i<n;i++){z|=U(std::popcount(w&x)&1)<<i;x=mul(x,x);}
    trans[j]=z;
    while(z&&basis[std::bit_width(z)-1])z^=basis[std::bit_width(z)-1];
    if(!z)break;
    basis[std::bit_width(z)-1]=z;
   }
   if(j!=n)continue;
   for(int t=0;t<5;t++){
    for(int x=1;x<(1<<B);x++){
     int j=std::countr_zero(unsigned(x));
     table[t][x]=table[t][x&(x-1)]^trans[B*t+j];
    }
   }
   break;
  }
 }
 U normal(U x)const{
  constexpr U a=(1<<B)-1;
  return table[0][x&a]^table[1][(x>>B)&a]^table[2][(x>>(2*B))&a]^table[3][(x>>(3*B))&a]^table[4][x>>(4*B)];
 }
 bool witness(U x,U y,U d)const{
  if(x<2||y<2||(x^y)<2)return false;
  if(pow(x,d-1)!=pow(x^1,d-1)||pow(y,d-1)!=pow(y^1,d-1)||pow(x,d-1)!=pow(y,d-1))return true;
  return false;
 }
 // d is represented between 1 and 2^n-1.
 bool search(U d,U &x,U &y)const{
  struct Record{U key,z;};
  const U limit=std::min(U((1ULL<<n)/2-1),U(8*std::sqrt(std::ldexp(1.,n)/n)+40));
  U len=std::bit_ceil(2*limit);
  std::vector<Record> tab(len);
  for(U s=1;s<=limit;s++){
   U z=2*s;
   U w=normal(delta(z,d));
   U key=w;int k=0;
   for(int i=1;i<n;i++){
    w=(w>>1)|((w&1)<<(n-1));
    if(w<key){k=i;key=w;}
   }
   U ix=((key*0x9e3779b97f4a7c15ULL)>>13)&(len-1);
   while(tab[ix].z&&tab[ix].key!=key)ix=(ix+1)&(len-1);
   if(!tab[ix].z){tab[ix]={key,(z<<6)|k};}
   else{
    U prev=tab[ix].z;
    x=fr(prev>>6,prev&63);y=fr(z,k);
    if(witness(x,y,d))return true;
   }
   if(key==0||key==mask){
    x=z;y=mul(z,z);
    if(witness(x,y,d))return true;
   }
  }
  return false;
 }
};
int main(){
 int n;
 U f,d,x,y;
 std::unique_ptr<Ring> ring;
 while(scanf("%d %lu %lu",&n,&f,&d)==3){
  if(!ring||ring->n!=n||ring->tail!=f) ring.reset(new Ring(n,f));
  Ring &r=*ring;
  if(!r.search(d,x,y))x=y=0;
  else assert(r.delta(x,d)==r.delta(y,d));
  printf("%d,%lu,%lu,%lu\n",n,d,x,y);
 }
}
