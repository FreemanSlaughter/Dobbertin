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
    void prepare(){
        F.assign(n,std::vector<E>(n));
        for(int k=0;k<n;k++){
            E z{};z[k/64]=u64(1)<<(k%64);
            for(int j=0;j<n;j++){F[j][k]=z;z=mul(z,z);}
        }
    }
    bool collision(int r,int t,int a,E&out){
        E x{u64(a)},u=x,v=x;
        for(unsigned w=a;w;w&=w-1){
            u=add(u,F[r][std::countr_zero(w)]);
            v=add(v,F[t][std::countr_zero(w)]);
        }
        E target=add(add(x,mul(x,x)),add(add(u,v),mul(u,v)));
        E base[N],tags[N];bool used[N]={};
        for(int k=0;k<n;k++){
            E value=(k==0)?target:add(mul(v,add(F[r][k],F[0][k])),mul(u,add(F[0][k],F[t][k])));
            E label=F[0][k];bool added=false;
            for(int h=0;h<W;h++){
                while(value[h]){
                    int l=64*h+std::countr_zero(value[h]);
                    if(!used[l]){
                        added=true;used[l]=true;
                        base[l]=value;tags[l]=label;break;
                    }
                    value=add(value,base[l]);label=add(label,tags[l]);
                }
                if(added)break;
            }
            if(!added && (label[0]&1)){out=add(label,F[0][0]);return true;}
        }
        return false;
    }
    void run(const std::vector<std::pair<int,int>>& pairs){
        prepare();

        for(auto [r,t]:pairs){
            for(int i=1;;i++){
                int a=2*i;
                if(a>=4096 || (n<16 && a>=(1<<n)))std::abort();
                E y;
                if(collision(r,t,a,y)){
                    printf("%d,%lu,%d,%d,%d,",n,tail,r,t,a);
                    for(int j=W-1;j>=0;j--)printf("%016lx",y[j]);
                    puts("");break;
                }
            }
        }
        fflush(stdout);
    }
};
std::vector<std::pair<int,int>> jobs[1025];
template<int W>
void search(int n){
    for(u64 p=3;p<65536;p+=2)if(std::popcount(p)%2==0){
        Field<W> f(n,p);
        if(f.isfield()){f.run(jobs[n]);return;}
    }
    std::abort();
}
int main(int argc,char**argv){
    int k,b,c;
    while(scanf("%d%d%d",&k,&b,&c)==3) jobs[k].emplace_back(b,c);
    for(int n=7;n<=1024;n+=2){
        if(jobs[n].empty())continue;
        switch((n+63)/64){
            case 1:search<1>(n);break;
            case 2:search<2>(n);break;
            case 3:search<3>(n);break;
            case 4:search<4>(n);break;
            case 5:search<5>(n);break;
            case 6:search<6>(n);break;
            case 7:search<7>(n);break;
            case 8:search<8>(n);break;
case 9:search<9>(n);break;
case 10:search<10>(n);break;
case 11:search<11>(n);break;
case 12:search<12>(n);break;
case 13:search<13>(n);break;
case 14:search<14>(n);break;
case 15:search<15>(n);break;
case 16:search<16>(n);break;
        }
    }
}
