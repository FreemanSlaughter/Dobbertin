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
    // Rows 0,1,2 contain T^k, T^(2k), and T^(k*2^t), respectively.
    std::vector<std::vector<E>> F;

    inline E add(E x, const E& y) const {
        for(int c=0;c<W;c++) x[c]^=y[c];
        return x;
    }
    // n is in ((W-1)*64,W*64]. Reduce each high limb in descending order.
    // For s small the tail can extend past T^s, hence the separate final fold.
    template<bool Square=false> inline E mul(const E& x, const E& y) const {
        static_assert(W>=3);
        u64 p[2*W]={};
        if constexpr(Square) {
            for(int b=0;b<W;b++){
                u128 v=clmul(x[b], x[b]);
                p[2*b]=u64(v); p[2*b+1]=u64(v>>64);
            }
        } else for(int b=0;b<W;b++) for(int c=0;c<W;c++) {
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
        for(int i=0;i<n;i++)x=mul<true>(x,x);
        return x==E{2};
    }
    void prepare(int t){
        F.assign(3,std::vector<E>(n));
        E z{2},w{1};
        for(int i=0;i<t;i++)z=mul<true>(z,z);
        for(int k=0;k<n;k++){
            E x{}; x[k/64]=u64(1)<<(k%64);
            F[0][k]=x; F[1][k]=mul<true>(x,x); F[2][k]=w;
            w=mul(w,z);
        }
    }
    E inverse(E y) const{
        E x=y; for(int j=1;j<n-1;j++)x=mul(mul(x,x),y);
        return mul(x,x);
    }
    bool collision(int t,int a,const E&inv,E&out){
        E x{u64(a)},u=x;
        for(unsigned v=a;v;v&=v-1)u=add(u,F[2][std::countr_zero(v)]);
        E b=mul(u,inv);
        std::vector<E> base(n),tags(n);bool used[N]={};
        for(int k=1;k<n;k++){
            E v=add(add(F[2][k],F[0][k]),mul(b,add(F[0][k],F[1][k])));
            E label=F[0][k];bool added=false;
            for(int h=0;h<W;h++){
                while(v[h]){
                    int l=64*h+std::countr_zero(v[h]);
                    if(!used[l]){
                        added=true;used[l]=true;
                        base[l]=v;tags[l]=label;break;
                    }
                    v=add(v,base[l]);label=add(label,tags[l]);
                }
                if(added)break;
            }
            if(!added && label!=x){out=label;return true;}
        }
        return false;
    }
    void run(){
        // For each t find the minimum over l by rounding lt/n to k.
        // Stop when the lower bound l(21l+19) excludes further improvement.
        int best=-1,bt=0,bl=0,bk=0,br=0;
        for(int t=3;t<=n/2;t++){
            int h=1000000000,l0=-1,k0=-1,r0=0;
            for(int l=1;l*(21*l+19)<h;l++){
                int k=(l*t+n/2)/n, r=l*t-k*n;
                int v=l*(21*l+12*std::abs(r)+19);
                if(v<h){h=v;l0=l;k0=k;r0=r;}
            }
            if(h>best){best=h;bt=t;bl=l0;bk=k0;br=r0;}
        }
        prepare(bt);
        for(int a=2;a<4096;a+=2){
            E x{u64(a)}, y;
            if(collision(bt,a,inverse(add(x,mul(x,x))),y)){
                #pragma omp critical
                {
                    printf("%d,%lu,%d,%d,",n,tail,bt,a);
                    for(int j=W-1;j>=0;j--)printf("%016lx",y[j]);
                    printf(",%d,%d,%d,%d\n",bl,bk,br,best);
                    fflush(stdout);
                    fprintf(stderr,"n=%d t=%d p=%lu score=%d x=%d\n",n,bt,tail,best,a);
                }
                return;
            }
        }
        std::abort();
    }
};

template<int n> void search(){
    // n is prime, no linear factor, hence T^(2^n)=T implies irreducibility.
    for(u64 p=3;p<65536;p+=2)if(std::popcount(p)%2==0){
        Field<(n+63)/64> f(n,p);
        if(f.isfield()){f.run();return;}
    }
    std::abort();
}

int main(){
    puts("n,p,t,x,y_hex,ell,k,r,minimum");
    #pragma omp parallel for schedule(dynamic,1) num_threads(2)
    for(int i=0;i<8;i++)switch(i){
        case 0: search<1279>();break;
        case 1: search<2203>();break;
        case 2: search<2281>();break;
        case 3: search<3217>();break;
        case 4: search<4423>();break;
        case 5: search<5003>();break;
        case 6: search<6079>();break;
        case 7: search<8191>();break;
    }
}
