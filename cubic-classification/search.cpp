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
#include <cassert>
#include <string>
#include <random>
#include <map>
#include <iostream>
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
        return fold(p);
    }
    inline E fold(u64 *p) const {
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

    using Vec=std::vector<E>;
    using Mat=std::vector<Vec>;
    using Bits=std::vector<unsigned>;
    const E zero{},one{1};
    std::vector<E> gen;
    void init(){
        E x{2};gen.resize(n);F.resize(n);
        for(int i=0;i<n;i++){gen[i]=x;x=mul(x,x);}
    }
    void prepare(int h){
        if(!F[h].empty())return;
        auto &m=F[h];m.resize(n);m[0]=one;
        for(int i=1;i<n;i++)m[i]=mul(m[i-1],gen[h]);
    }
    E frob(const E& x,int h) const{
        if(h==0 || x==zero || x==one)return x;
        if(h==1)return mul(x,x);
        E v{};const auto&m=F[h];
        for(int i=0;i<W;i++)for(u64 a=x[i];a;a&=a-1)
            v=add(v,m[64*i+std::countr_zero(a)]);
        return v;
    }
    E inv(E x){
        assert(x!=zero);
        if(x==one)return x;
        E y=x;
        int len=1;
        for(int bit=std::bit_floor(unsigned(n-1))/2;bit;bit/=2){
            prepare(len);
            y=mul(y,frob(y,len));
            len*=2;
            if((n-1)&bit){y=mul(mul(y,y),x);++len;}
        }
        return mul(y,y);
    }
    Mat prod(const Mat& a,const Mat& b)const{
        int k=a.size();Mat c(k,Vec(k));
        for(int i=0;i<k;i++)for(int j=0;j<k;j++){
            u64 limbs[2*W]={};
            for(int l=0;l<k;l++){
                const E&x=a[i][l];const E&y=b[l][j];
                for(int m=0;m<W;m++)for(int r=0;r<W;r++){
                    u128 v=clmul(x[m],y[r]);
                    limbs[m+r]^=u64(v);
                    limbs[m+r+1]^=u64(v>>64);
                }
            }
            c[i][j]=fold(limbs);
        }
        return c;
    }
    Mat power(const Mat&m,int h){
        prepare(h);
        Mat v=m;
        for(auto&r:v)for(auto& x:r)x=frob(x,h);
        return v;
    }

    bool solve(Mat &a,int cols,bool full, Vec& solution){
        int rows=a.size(),width=a[0].size(),r=0;
        Bits piv;
        for(int j=0;j<cols && r<rows;j++){
            int s=r;while(s<rows && a[s][j]==zero)s++;
            if(s==rows)continue;
            std::swap(a[r],a[s]); E v=inv(a[r][j]);
            for(int l=j;l<width;l++)a[r][l]=mul(a[r][l],v);
            for(int i=0;i<rows;i++)if(i!=r && a[i][j]!=zero){
                E x=a[i][j];
                for(int l=j;l<width;l++)a[i][l]=add(a[i][l],mul(a[r][l],x));
            }
            piv.push_back(j);r++;
        }
        if(full)return r==rows;
        for(int i=r;i<rows;i++)if(a[i].back()!=zero)return false;
        solution.assign(cols+1,zero);solution[cols]=one;
        for(int i=0;i<r;i++)solution[piv[i]]=a[i].back();
        return true;
    }
    int p;unsigned tailp;
    unsigned mulp(unsigned x,unsigned y)const{
        unsigned z=0;
        while(y){
            if(y&1)z^=x;
            y>>=1;x*=2;if(x>>p)x^=tailp|(1u<<p);
        }
        return z;
    }
    unsigned fpow(unsigned x,int h)const{
        for(int k=h%p;k>0;k--)x=mulp(x,x);
        return x;
    }
    Vec mulbase(const Vec& a,unsigned y)const{
        Vec z(p);
        for(int i=0;i<p;i++){
            unsigned t=mulp(1u<<i,y);
            while(t){int j=std::countr_zero(t);z[j]=add(z[j],a[i]);t&=t-1;}
        }
        return z;
    }
    Vec plus(Vec a,const Vec& b)const{
        for(int i=0;i<p;i++)a[i]=add(a[i],b[i]);
        return a;
    }
    Vec mult(const Vec& a,const Vec& b)const{
        Vec z(p);
        for(int i=0;i<p;i++)if(b[i]!=zero){
            Vec t=mulbase(a,1u<<i);
            for(int j=0;j<p;j++)z[j]=add(z[j],mul(t[j],b[i]));
        }
        return z;
    }

    Vec powK(const Vec&a,int b){
        prepare(b%n);
        Vec t(p);
        for(int i=0;i<p;i++){
            unsigned m=fpow(1u<<i,b);
            E v=frob(a[i],b%n);
            while(m){int j=std::countr_zero(m);t[j]=add(t[j],v);m&=m-1;}
        }
        return t;
    }
    bool trial(int b,int c,int i,int j,int step,const Vec&u, Vec&answer){
        int d=p*j;
        Vec X=plus(u,powK(u,b)),Y=plus(u,powK(u,c)),sum=plus(X,Y);
        Vec target=plus(plus(plus(u,mult(u,u)),sum),mult(X,Y));
        Mat a(p,Vec(p+d+1));Vec sol;
        for(int l=0;l<p;l++){
            auto lead=mulbase(X,fpow(1u<<l,c));
            auto mid=mulbase(Y,fpow(1u<<l,b));
            auto low=mulbase(sum,1u<<l);
            for(int k=0;k<p;k++){
                a[k][l]=lead[k];
                a[k][p+l]=low[k];
                a[k][p+i*p+l]=add(a[k][p+i*p+l],mid[k]);
            }
            a[l].back()=target[l];
        }
        if(!solve(a,p,true,sol))return false;
        Mat M(d+1,Vec(d+1));
        for(int k=0;k<d-p;k++)M[k][k+p]=one;
        for(int k=0;k<p;k++)std::copy(a[k].begin()+p,a[k].end(),M[d-p+k].begin());
        M[d][d]=one;
        // Product sigma^(q-1)(M) ... sigma(M) M by doubling.
        Mat P=M;int len=1;
        std::vector<Mat> stages;
        for(int k=std::bit_floor(unsigned(n))/2;k;k/=2){
            stages.push_back(P);
            P=prod(power(P,(len*step)%n),P);len*=2;
            if(n&k){
                auto next=power(M,(len*step)%n);
                std::rotate(P.begin(),P.begin()+p,P.end()-1);
                Mat last(p,Vec(d+1));
                for(int l=0;l<p;l++)for(int h=0;h<=d;h++){
                    int pos=h==d?d:(h+d-p)%d;
                    E t=next[d-p+l][h];
                    if(t!=zero)for(int v=0;v<=d;v++)last[l][v]=add(last[l][v],mul(t,P[pos][v]));
                }
                for(int l=0;l<p;l++)P[d-p+l]=last[l];
                len++;
            }
        }
        assert(len==n);
        for(int l=0;l<=d;l++)P[l][l]=add(P[l][l],one);
        if(!solve(P,d,false,sol))return false;


        // Project an orbit of odd length onto a fixed vector.
        Vec w=sol;
        auto apply_power=[&](const Mat& mat,int inverse_step,const Vec& base){
            prepare(inverse_step);
            Vec out=base;
            for(int l=0;l<=d;l++){
                E v{};
                for(int h=0;h<=d;h++){
                    auto&t=mat[l][h];
                    if(t==one)v=add(v,w[h]);
                    else if(t!=zero)v=add(v,mul(t,w[h]));
                }
                out[l]=add(out[l],frob(v,inverse_step));
            }
            return out;
        };
        len=1;int r=0;
        for(int k=std::bit_floor(unsigned(n))/2;k;k/=2){
            w=apply_power(stages[r++],n-(len*step)%n,w);
            len*=2;
            if(n&k){w=apply_power(M,n-step,sol);len++;}
        }
        w.resize(p);
        Vec test=plus(mult(X,plus(w,powK(w,c))),mult(Y,plus(w,powK(w,b))));
        assert(test==target);
        answer=w;return true;
    }
    void emit(const Vec&v){
        for(auto x:v){
            int j=W-1;
            while(j>0 && !x[j])j--;
            printf(",%lx",x[j--]);
            for(;j>=0;j--)printf("%016lx",x[j]);
        }
    }
    bool run(int pnew,int b0,int c0,int limit){
        p=pnew;assert(p<31);
        if(p==9)tailp=17;
        else for(tailp=3;;tailp+=2)if(std::popcount(tailp)%2==0 && fpow_test())break;
        int b=b0,c=c0;
        int i=0,j=1,step=c%n;
        if(b%n!=0){
            j=3;
            if(b%n==2 && c%n==3){i=2;step=1;}
            else{
                assert(b%n==1 && c%n==n/2);
                b=p*n-c0;c=(p*n+b0-c0)%(p*n);
                i=1;step=n/2+1;
            }
        }
        assert(b%n==i*step%n && c%n==j*step%n);
        std::mt19937_64 rng((u64(n*p)<<32)+b0*p*n+c0);
        Vec u(p),z;
        for(int trialnum=1;trialnum<=limit;trialnum++){
            for(auto& x:u){for(auto& y:x)y=rng();x[W-1]&=mask;}
            if(trial(b,c,i,j,step,u,z)){
                printf("%d,%d,%d,%d,%u,%lu,%d",p,n,b0,c0,tailp,tail,trialnum);
                emit(u);emit(z);puts("");return true;
            }
        }
        fprintf(stderr,"failed %d %d %d %d\n",p,n,b0,c0);
        return false;
    }
    bool fpow_test()const{
        unsigned a=2;
        for(int h=0;h<p;h++)a=mulp(a,a);
        return a==2;
    }
};

using Job=std::array<int,3>;
template<int W>
void batch(int n,const std::vector<Job>& list){
    for(u64 f=3;f<65536;f+=2)if(std::popcount(f)%2==0){
        Field<W> K(n,f);
        if(!K.isfield())continue;
        K.init();
        for(auto [p,b,c]:list)K.run(p,b,c,192);
        fflush(stdout);return;
    }
    abort();
}
int main(){
    int p,q,b,c;
    std::map<int,std::vector<Job>> jobs;
    while(scanf("%d%d%d%d",&p,&q,&b,&c)==4)jobs[q].push_back({p,b,c});
    for(auto &[n,list]:jobs)switch((n+63)/64){
        case 1:batch<1>(n,list);break;
        case 2:batch<2>(n,list);break;
        case 3:batch<3>(n,list);break;
        case 4:batch<4>(n,list);break;
        case 5:batch<5>(n,list);break;
        case 6:batch<6>(n,list);break;
        case 7:batch<7>(n,list);break;
        case 8:batch<8>(n,list);break;
        case 9:batch<9>(n,list);break;
        case 10:batch<10>(n,list);break;
        case 11:batch<11>(n,list);break;
        case 12:batch<12>(n,list);break;
        case 13:batch<13>(n,list);break;
        case 14:batch<14>(n,list);break;
        case 15:batch<15>(n,list);break;
        case 16:batch<16>(n,list);break;
        case 17:batch<17>(n,list);break;
        case 18:batch<18>(n,list);break;
        case 19:batch<19>(n,list);break;
        case 20:batch<20>(n,list);break;
        case 21:batch<21>(n,list);break;
        case 22:batch<22>(n,list);break;
        case 23:batch<23>(n,list);break;
        case 24:batch<24>(n,list);break;
        default:abort();
    }
}
