// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma once
#include <immintrin.h>
#include <cstdint>
namespace apn39 {
using I=uint32_t; using U=uint64_t; using Z=__m512i;
constexpr U h=994133479,r=553,M=(1ull<<39)-1;
static_assert(h*r==M);
inline Z vz(U a){return _mm512_set1_epi64(a);}
inline Z add(Z a,Z b){return _mm512_add_epi64(a,b);}
inline Z sub(Z a,Z b){return _mm512_sub_epi64(a,b);}
inline Z mul(Z a,Z b){return _mm512_mul_epu32(a,b);}
inline Z correct(Z a){return _mm512_min_epu32(a,sub(a,vz(h)));}
inline Z load8(const I *p){return _mm512_cvtepu32_epi64(_mm256_loadu_si256((const __m256i*)p));}
struct Constants{
 Z d,du;
 explicit Constants(U e):d(vz(e)),du(vz((e<<32)/h)){}
};
// a,b<h. Returns b−ea modulo h in [0,3h).
inline Z raw(Z a,Z b,Constants s){
 Z q=_mm512_srli_epi64(mul(s.du,a),32);
 return sub(add(b,add(vz(2*h),mul(q,vz(h)))),mul(s.d,a));
}
inline Z reverse39(Z a){
 Z z=_mm512_gf2p8affine_epi64_epi8(a,vz(0x8040201008040201ULL),0);
 return _mm512_srli_epi64(_mm512_shuffle_epi8(z,_mm512_set_epi64(0x08090a0b0c0d0e0fULL,0x0001020304050607ULL,0x08090a0b0c0d0e0fULL,0x0001020304050607ULL,0x08090a0b0c0d0e0fULL,0x0001020304050607ULL,0x08090a0b0c0d0e0fULL,0x0001020304050607ULL)),25);
}
inline Z nonlinear(Z u){
 u=correct(correct(u));
 Z x=mul(u,vz(r));
 Z y=_mm512_and_si512(x,_mm512_or_si512(_mm512_srli_epi64(x,37),_mm512_slli_epi64(x,2)));
 y=_mm512_xor_si512(y,x);
 Z ry=reverse39(y);
 Z aa=_mm512_clmulepi64_epi128(x,ry,0x00);
 Z bb=_mm512_clmulepi64_epi128(x,ry,0x11);
 Z lo=_mm512_unpacklo_epi64(aa,bb),hi=_mm512_unpackhi_epi64(aa,bb);
 return _mm512_xor_si512(lo,_mm512_shrdi_epi64(lo,hi,39));
}
template<int W> inline void pass(const I *__restrict a,const I *__restrict b,I *__restrict out,I count,I e){
 Constants c(e);
 for(I pos=0;pos<count;pos+=8*W){
  Z value[W];
  #pragma GCC unroll 16
  for(int w=0;w<W;w++)value[w]=raw(load8(a+pos+w*8),load8(b+pos+w*8),c);
  #pragma GCC unroll 16
  for(int w=0;w<W;w++)value[w]=nonlinear(value[w]);
  #pragma GCC unroll 16
  for(int w=0;w<W;w++)_mm256_storeu_si256((__m256i*)(out+pos+w*8),_mm512_cvtepi64_epi32(value[w]));
 }
}
}
