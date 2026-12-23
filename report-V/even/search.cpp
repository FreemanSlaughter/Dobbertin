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
    // F[i][k] = T^(k*2^i).
    std::vector<std::vector<E>> F;

    inline E add(E x, const E& y) const {
        for(int c=0;c<W;c++) x[c]^=y[c];
        return x;
    }
    // n is in ((W-1)*64,W*64]. Reduce each high limb in descending order.
    // For s small the tail can extend past T^s, hence the separate final fold.
    inline E mul(const E& x, const E& y) const {
        u64 p[2*W]={};
        if(&x==&y){
            for(int b=0;b<W;b++){
                u128 v=clmul(x[b],x[b]); p[2*b]=u64(v); p[2*b+1]=u64(v>>64);
            }
        }else for(int b=0;b<W;b++) for(int c=0;c<W;c++) {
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
    using Poly = std::array<u64,W+1>;
    static int degree(const Poly& f) {
        for(int j=W;j>=0;--j)
            if(f[j]) return j*64+63-std::countl_zero(f[j]);
        return -1;
    }
    bool coprime(E x) const {
        Poly a{},b{tail};
        std::copy(x.begin(),x.end(),a.begin());
        b[n/64] ^= u64(1)<<(n%64);
        while(true) {
            int i=degree(a), j=degree(b);
            if(i<0 || j<0) return i==0 || j==0;
            if(i<j) {std::swap(a,b);std::swap(i,j);}
            int w=(i-j)/64, r=(i-j)%64;
            for(int k=w;k<=W;k++){
                a[k]^=b[k-w]<<r;
                if(r && k>w) a[k]^=b[k-w-1]>>(64-r);
            }
        }
    }
    bool isfield() const {
        E x{2};
        for(int i=1;i<=n;i++){
            x=mul(x,x);
            if(i<n && n%i==0 && !coprime(add(x,E{2}))) return false;
        }
        return x==E{2};
    }
    void prepare(){
        F.assign(n+1,std::vector<E>(n));
        for(int k=0;k<n;k++){
            E z{};z[k/64]=u64(1)<<(k%64);
            for(int j=0;j<=n;j++){F[j][k]=z;z=mul(z,z);}
        }
    }
    E inverse(E y) const{
        E x=y; for(int j=1;j<n-1;j++)x=mul(mul(x,x),y);
        return mul(x,x);
    }
    bool collision(int t,int a,const E&inv,E&out){
        E x{u64(a)},u=x;
        for(unsigned v=a;v;v&=v-1)u=add(u,F[t][std::countr_zero(v)]);
        E b=mul(u,inv);
        E base[N],tags[N];bool used[N]={};
        for(int k=1;k<n;k++){
            E v=add(add(F[t][k],F[0][k]),mul(b,add(F[0][k],F[1][k])));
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
    void run(const std::vector<int>& lengths){
        prepare();
        std::vector<E> inv(1);
        for(int t:lengths){
            for(int i=1;;i++){
                int a=2*i;
                if(a>=4096 || (n<16 && a>=(1<<n)))std::abort();
                if(int(inv.size())<=i){
                    E x{u64(a)};
                    inv.push_back(inverse(add(x,mul(x,x))));
                }
                E y;
                if(collision(t,a,inv[i],y)){
                    printf("%d,%lu,%d,%d,",n,tail,t,a);
                    for(int j=W-1;j>=0;j--)printf("%016lx",y[j]);
                    puts("");break;
                }
            }
        }
        fflush(stdout);
    }
};

template<int W>
void search(int n, const std::vector<int>& lengths){
    for(u64 p=3;p<65536;p+=2)if(std::popcount(p)%2==0){
        Field<W> f(n,p);
        if(f.isfield()){f.run(lengths);return;}
    }
    std::abort();
}
int main(){
    std::array<std::vector<int>,1023> lengths;
    int n,t;
    while(scanf("%d%d",&n,&t)==2){
        if(n<7 || n>1022 || n%2!=0 || t<3 || t>=n) std::abort();
        lengths[n].push_back(t);
    }
    for(n=8;n<=1022;n+=2) if(!lengths[n].empty()) {
        switch((n+63)/64){
            case 1:search<1>(n,lengths[n]);break;
            case 2:search<2>(n,lengths[n]);break;
            case 3:search<3>(n,lengths[n]);break;
            case 4:search<4>(n,lengths[n]);break;
            case 5:search<5>(n,lengths[n]);break;
            case 6:search<6>(n,lengths[n]);break;
            case 7:search<7>(n,lengths[n]);break;
            case 8:search<8>(n,lengths[n]);break;
            case 9:search<9>(n,lengths[n]);break;
            case 10:search<10>(n,lengths[n]);break;
            case 11:search<11>(n,lengths[n]);break;
            case 12:search<12>(n,lengths[n]);break;
            case 13:search<13>(n,lengths[n]);break;
            case 14:search<14>(n,lengths[n]);break;
            case 15:search<15>(n,lengths[n]);break;
            case 16:search<16>(n,lengths[n]);break;
        }
    }
}
