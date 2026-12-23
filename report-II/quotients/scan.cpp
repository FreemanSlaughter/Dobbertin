// Gold quotient search. GCC -std=c++20 -march=native -O3
#include <algorithm>
#include <numeric>
#include <array>
#include <bit>
#include <cstdint>
#include <cstring>
#include <cstdlib>
#include <cstdio>
#include <immintrin.h>
#include <memory>
#include <vector>
#include <omp.h>

using u64 = uint64_t;
using u128 = __uint128_t;

// Product in F2[T] of two polynomials of degree < 64.
inline u128 clmul(u64 x, u64 y){
    return (u128)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0);
}

template<int W> struct Field {
    static const int N=64*W;
    using E = std::array<u64,W>;
    const int n, s;
    const u64 tail, mask;
    // F[i][k] = T^(k*2^i).
    E F[N][N];

    inline E add(E x, const E& y) const {
        for(int c=0;c<W;c++) x[c]^=y[c];
        return x;
    }
    // n is in ((W-1)*64,W*64]. Reduce each high limb in descending order.
    // For s small the tail can extend past T^s, hence the separate final fold.
    inline E mul(const E& x, const E& y) const {
        u64 p[2*W]={};
        for(int b=0;b<W;b++) for(int c=0;c<W;c++) {
            u128 v=clmul(x[b], y[c]);
            p[b+c]^=u64(v);
            p[b+c+1]^=u64(v>>64);
        }
        if constexpr (W==1) {
            u128 v=p[0]|(u128(p[1])<<64);
            while(v>>n) v=(u64(v)&mask)^clmul(v>>n,tail);
            return E{u64(v)};
        } else {
            // First replace T^(64W) by T^(64-s) * tail.
            u128 t=u128(tail)<<(64-s);
            for(int b=W-1;b>=0;b--){
                u64 a=p[b+W]; p[b+W]=0;
                u128 v=clmul(a,u64(t));
                p[b]^=u64(v);
                p[b+1]^=u64(v>>64);
                if(t>>64){
                    // high part of t is small (<2^32). W=2 needs a second fold.
                    v=clmul(a,u64(t>>64));
                    p[b+1]^=u64(v);
                    p[b+2]^=u64(v>>64);
                    if constexpr(W==2){
                        u64 c=p[b+2]; p[b+2]=0;
                        v=clmul(c,u64(t));
                        p[b]^=u64(v);
                        p[b+1]^=u64(v>>64)^u64(clmul(c,u64(t>>64)));
                    }
                }
            }
            if(s<64){
                u128 v=clmul(p[W-1]>>s,tail);
                p[W-1]&=mask; p[0]^=u64(v); p[1]^=u64(v>>64);
                if constexpr(W==2) {
                    v=clmul(p[1]>>s,tail);
                    p[1]&=mask; p[0]^=u64(v);
                }
            }
            E z; std::memcpy(z.data(),p,sizeof(E)); return z;
        }
    }

    Field(int n, u64 p):n(n),s(n-64*(W-1)),tail(p),mask(~u64(0)>>(64-s)){
        if(s<=0||s>64||tail>=u64(1)<<32) std::abort();
        for(int k=0;k<n;k++){
            E z{}; z[k/64]=u64(1)<<(k%64);
            for(int i=0;i<n;i++){
                F[i][k]=z; z=mul(z,z);
            }
            if(z!=F[0][k]) std::abort();
        }
    }
    E frob(E x,int i) const {
        E z{};
        for(int j=0;j<W;j++) for(u64 a=x[j];a;a&=a-1)
            z=add(z,F[i][j*64+std::countr_zero(a)]);
        return z;
    }
    struct Row { E a,b,t,v;};
    bool solve(int i,int j,E u,E &t,E &v) {
        Row rows[2*N]; bool seen[2*N]={};
        auto insert=[&](Row &z){
          for(int j=0;j<2*W;++j){
            u64 &a=j<W?z.a[j]:z.b[j-W];
            while(a){
               int k=64*j+std::countr_zero(a);
               if(!seen[k]) {seen[k]=true;rows[k]=z;return false;}
               auto &r=rows[k];
               z.a=add(z.a,r.a); z.b=add(z.b,r.b); z.t=add(z.t,r.t); z.v=add(z.v,r.v);
            }
          }
          return true;
        };
        E a=frob(u,i),b=frob(u,j);
        for(int k=1;k<n;++k){
          auto x=F[0][k];
          Row r{add(x,F[i][k]),add(x,F[j][k]),x,{}};
          insert(r);
        }
        for(int k=0;k<n;++k){
          auto x=F[0][k];
          Row r{add(mul(x,a),mul(u,F[i][k])),add(mul(x,b),mul(u,F[j][k])),{},x};
          insert(r);
        }
        Row z{E{1},E{1},{},{}};
        if(!insert(z))return false;
        t=z.t; v=z.v; return true;
    }
    void run(){
       for(int i=1;i<=(n-1)/2;i++)for(int j=i+1;j<=n/2;j++) {
        if(std::gcd(j-i,n)>1 || std::gcd(j+i,n)>1)continue;
        if(n%2==0) {
           if((i^j)%2==0)continue;
           int even=i%2?j:i,odd=i%2?i:j;
           if((n/std::gcd(even,n))%2==0 || std::gcd(odd,n)>1)continue;
        }
        if((3*i-j)%n==0 || (3*i+j)%n==0 || (3*j-i)%n==0 || (3*j+i)%n==0)continue;
        bool ok=false;
        for(int m=1;m<=150;m++) {
           E u{},t{},v{};
           for(int r=0;r<W;r++)u[r]=(0x9e3779b97f4a7c15ULL*m)^(0x14577be8ca9fe331ULL*(r+7*m));
           u[W-1]&=mask;
           if(solve(i,j,u,t,v)){
              printf("%d,%d,%d,%lu",n,i,j,tail);
              for(E x:{add(add(t,u),v),add(t,u),add(t,v),add(t,E{1})}){
                printf(",");
                for(int r=W;r--;)printf("%016lx",x[r]);
              }
              puts("");ok=true;break;
           }
        }
        if(!ok)fprintf(stderr,"UNRESOLVED %d %d %d\n",n,i,j);
       }
       fflush(stdout);fprintf(stderr,"completed %d\n",n);
    }
};
int main(int argc,char** argv){
 int n,p;while(scanf("%d%d",&n,&p)==2) if((argc==2 || n%2==atoi(argv[2])) && n<=atoi(argv[1])){
  if(n<=64)Field<1>(n,p).run();
  else if(n<=128)Field<2>(n,p).run();
  else if(n<=192)Field<3>(n,p).run();
  else Field<4>(n,p).run();
 }
}
