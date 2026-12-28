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


    Field(int n,u64 p):n(n),s(n-64*(W-1)),tail(p),mask(~u64(0)>>(64-s)){}
    bool isfield() const {
        E x{2};
        for(int i=0;i<n;i++)x=mul(x,x);
        return x==E{2};
    }
    inline E sq(const E& x) const {return mul(x,x);}
    E trmask{};
    void init(){
        for(int j=0;j<n;j++){
            E z{}; z[j/64]=u64(1)<<(j%64);
            E u{};
            for(int i=0;i<n;i++)u=add(sq(u),z);
            if(u[0])trmask[j/64]|=u64(1)<<(j%64);
        }
    }
    int tr(const E& x){
        u64 z=0;
        for(int i=0;i<W;i++)z^=x[i]&trmask[i];
        return std::popcount(z)&1;
    }
    E bm(E x){
        // C(t)=Norm(1+t X) from linear recurrence for the traces of X^i.
        E c{1},b{1},r{},power{1};
        int ell=0,j=-1;
        for(int i=0;i<2*n;i++){
            for(int a=W-1;a>0;a--)r[a]=(r[a]<<1)|(r[a-1]>>63);
            r[0]=(r[0]<<1)|tr(power);
            power=mul(power,x);
            u64 v=0;
            for(int a=0;a<W;a++)v^=c[a]&r[a];
            if(std::popcount(v)%2){
                E old=c;
                int l=i-j,m=l/64,t=l%64;
                for(int a=m;a<W;a++)c[a]^=b[a-m]<<t;
                if(t)for(int a=m+1;a<W;a++)c[a]^=b[a-m-1]>>(64-t);
                if(2*ell<=i){
                    ell=i+1-ell;
                    j=i;b=old;
                }
            }
        }
        if(ell!=n)std::abort();
        // Verify C directly by evaluating its reciprocal polynomial on x.
        E val{1};
        for(int i=1;i<=n;i++){
            val=mul(val,x);
            val[0]^=c[i/64]>>(i%64)&1;
        }
        if(val!=E{}||!(c[0]&1)||((c[n/64]>>(n%64))!=1))std::abort();
        c[0]^=1;
        return c;
    }
    void run(u64 seed,const std::vector<int>& steps){
        E y{seed};
        if(n>=13){
            u64 h=seed;
            for(int j=0;j<W;j++){
                h^=h<<13;h^=h>>7;h^=h<<17;
                y[j]=h;
            }
            y[W-1]&=mask;
            y[0]|=2;
        }
        E x=add(y,sq(y)),g=add(E{1},x),P=bm(x);
        std::vector<E> powers(n);
        powers[0]=g;
        for(int j=1;j<n;j++)powers[j]=sq(powers[j-1]);
        if(x==E{}||x==E{1}||sq(powers[n-1])!=g)std::abort();
        int e=P[0]>>2&1;
        int t=0;
        for(int j=1;j<=n;j+=2)t^=(P[j/64]>>(j%64))&1;
        char hex[16*W+1];
        for(int j=0;j<W;j++)std::sprintf(hex+16*j,"%016lx",P[W-j-1]);
        printf("%d,%lu,%lu,%s",n,tail,seed,hex);
        for(int b:steps){
            E a{},h{1};
            for(int j=1;j<n;j+=2)a=add(a,powers[(j*b)%n]);
            for(int j=0;;j++){
                if((j*(n-b))%n==1)break;
                h=mul(h,powers[(j*(n-b))%n]);
            }
            E a2=sq(a);
            int J=tr(add(a,mul(a2,add(a,x))));
            int v=tr(h),w=tr(mul(h,add(a,a2)));
            printf(",%d:%d%d%d%d%d",b,e,J,v,w,t);
        }
        puts("");
    }
};
#include <map>
using Group=std::map<u64,std::vector<int>>;
template<int W>void run(int n,u64 f,const Group& g){
    if(f>=65536||f>=(n<16?1u<<n:65536)||!(f&1)||std::popcount(f)%2)std::abort();
    Field<W> F(n,f);
    if(!F.isfield())std::abort();
    F.init();
    for(auto &[s,v]:g)F.run(s,v);
}
int main(){
    std::map<int,std::pair<u64,Group>> all;
    int n,b;
    u64 f,seed;
    char line[256];
    while(fgets(line,sizeof(line),stdin)){
        if(sscanf(line,"%d,%lu,%lu,%d",&n,&f,&seed,&b)!=4)std::abort();
        if(n<3||n>1535||b<=1||b>=n)std::abort();
        for(int i=2;i*i<=n;i++)if(n%i==0)std::abort();
        auto &[u,g]=all[n];
        if(u&&u!=f)std::abort();
        u=f;g[seed].push_back(b);
    }
    for(auto &[n,fg]:all){
        auto &[f,g]=fg;
        switch((n+63)/64){
case 1: run<1>(n,f,g);break;
case 2: run<2>(n,f,g);break;
case 3: run<3>(n,f,g);break;
case 4: run<4>(n,f,g);break;
case 5: run<5>(n,f,g);break;
case 6: run<6>(n,f,g);break;
case 7: run<7>(n,f,g);break;
case 8: run<8>(n,f,g);break;
case 9: run<9>(n,f,g);break;
case 10: run<10>(n,f,g);break;
case 11: run<11>(n,f,g);break;
case 12: run<12>(n,f,g);break;
case 13: run<13>(n,f,g);break;
case 14: run<14>(n,f,g);break;
case 15: run<15>(n,f,g);break;
case 16: run<16>(n,f,g);break;
case 17: run<17>(n,f,g);break;
case 18: run<18>(n,f,g);break;
case 19: run<19>(n,f,g);break;
case 20: run<20>(n,f,g);break;
case 21: run<21>(n,f,g);break;
case 22: run<22>(n,f,g);break;
case 23: run<23>(n,f,g);break;
case 24: run<24>(n,f,g);break;
default: std::abort();
}
}
}
