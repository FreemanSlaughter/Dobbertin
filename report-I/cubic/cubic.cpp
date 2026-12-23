// Exact exclusion of cubic APN monomials, using binary linear systems.
// Compile: g++ -std=c++20 -march=native -O3 -fopenmp cubic.cpp -o cubic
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

    // K[g] is a binary basis of the subfield GF(2^g).
    std::array<std::vector<E>, N> K;
    Field(int n, u64 p):n(n),s(n-64*(W-1)),tail(p),mask(~u64(0)>>(64-s)){
        if(s<=0||s>64||tail>=u64(1)<<32) std::abort();
        for(int k=0;k<n;k++){
            E z{}; z[k/64]=u64(1)<<(k%64);
            for(int i=0;i<n;i++){
                F[i][k]=z; z=mul(z,z);
            }
            if(z!=F[0][k]) std::abort();
        }
        for(int g=2;g<=n/2;g++) if(n%g==0){
            Span S;
            for(int k=0;k<n && (int)K[g].size()<g;k++){
                E y{};
                for(int i=0;i<n;i+=g) y=add(y,F[i][k]);
                if(!S.push(y)) K[g].push_back(y);
            }
            if((int)K[g].size()!=g) std::abort();
        }
    }
    E frob(E x,int i) const {
        E z{};
        for(int j=0;j<W;j++) for(u64 a=x[j];a;a&=a-1)
            z=add(z,F[i][j*64+std::countr_zero(a)]);
        return z;
    }
    // Binary elimination. Three tags store coefficients on x, lambda, nu.
    struct Span {
        E basis[N], x[N], l[N], v[N];
        bool used[N]={};
        bool insert(E z, E &X, E &L, E &V){
            for(int c=0;c<W;c++)while(z[c]){
                int k=64*c+std::countr_zero(z[c]);
                if(!used[k]){
                    used[k]=true; basis[k]=z; x[k]=X; l[k]=L; v[k]=V;
                    return false;
                }
                for(int d=0;d<W;d++){
                    z[d]^=basis[k][d]; X[d]^=x[k][d];
                    L[d]^=l[k][d]; V[d]^=v[k][d];
                }
            }
            return true;
        }
        bool push(E z, E X={}, E L={}, E V={}){
            return insert(z,X,L,V);
        }
    };
    struct Witness { E a, x; };
    // Solve D_1 f(x+a)+D_1 f(x)=0. For g>1 allow a to be
    // replaced by lambda*a+mu with lambda,mu in GF(2^g).
    bool collision(int i, int j, int g, E a, Witness& w) const {
        E b=frob(a,i), c=frob(a,j);
        E ab=add(a,b), ac=add(a,c);
        Span S;
        for(int k=1;k<n;k++){
            E x=F[0][k];
            S.push(add(mul(ab,add(F[j][k],x)),mul(ac,add(F[i][k],x))),x);
        }
        E linear=add(ab,c), quad=add(mul(ab,c),mul(a,b));
        E x{}, l{}, v{};
        if(g==1){
            if(!S.insert(add(linear,quad),x,l,v))return false;
            w={a,x};return true;
        }
        if(frob(a,g)==a)return false;
        // B(a,x) + lambda*Q(a) + nu = L(a), then mu^2+mu=lambda*nu.
        for(E e:K[g]) S.push(e,{}, {},e);
        for(E e:K[g]) S.push(mul(quad,e),{},e);
        if(!S.insert(linear,x,l,v) || l==E{})return false;
        Span T;
        for(E e:K[g]) T.push(add(mul(e,e),e),e);
        E mu{}, l0{}, v0{};
        if(!T.insert(mul(l,v),mu,l0,v0))return false;
        w={add(mul(a,l),mu),x};return true;
    }
    int test(int i,int j,Witness& w) const {
        int g=std::gcd(n,std::gcd(i,j));
        if(2*j==n && n%(4*g)==0){
            for(E a:K[2*g])
                if(frob(a,g)!=a && collision(i,j,1,a,w)) return 1;
        }
        for(int m=1;m<=256;m++) {
            E a{(u64(m)*0x9e3779b97f4a7c15ULL)&~u64(1)};
            if constexpr(W==1) a[0]&=mask;
            if(a[0] && collision(i,j,n==14?1:g,a,w)) return m;
        }
        return 0;
    }
};

// Canonical representatives are the least integers in their rotation orbits.
bool canonical(int n, int i, int j){
    return std::pair(j,i)<=std::min(std::pair(n-i,j-i),std::pair(n+i-j,n-j));
}
bool standard(int n,int i,int j){
    return (n&1) && ((i==2 && j==3)||(i==1 && j==(n-1)/2));
}
struct Task {int n;u64 p;};
struct Result {
    int representatives=0, parity=0, norm=0, fano=0, known=0, rejected=0, maxtries=0, trials=0;
    std::vector<std::pair<int,int>> unresolved;
};
template<int W> Result check(Task t, bool cert){
    auto [n,p]=t;
    auto f=std::make_unique<Field<W>>(n,p);
    FILE* out=nullptr;
    if(cert){
        char name[40]; snprintf(name,sizeof(name),"witnesses/%03d.bin",n);
        out=fopen(name,"wb"); if(!out) std::abort();

    }
    Result r;
    for(int j=2;j<n;j++) for(int i=1;i<j;i++){
        if(!canonical(n,i,j)) continue;
        r.representatives++;
        // Restriction to F4 must be APN. This forces i and j both even.
        if(!(n&1)&&((i|j)&1)){ r.parity++; continue; }
        if(3*i==n && j==2*i){r.norm++; continue;}
        if(standard(n,i,j)){ r.known++; continue; }
        int g=std::gcd(n,std::gcd(i,j));
        if(g>2 && n==7*g && (i==g||i==2*g) && j==3*g){r.fano++;continue;}
        typename Field<W>::Witness w;
        int m=f->test(i,j,w);
        if(!m){r.unresolved.push_back({i,j});continue;}
        if(out){
            int bytes=(n+7)/8;
            if(fwrite(w.a.data(),1,bytes,out)!=size_t(bytes) ||
               fwrite(w.x.data(),1,bytes,out)!=size_t(bytes))std::abort();
        }
        r.rejected++; r.trials+=m; r.maxtries=std::max(r.maxtries,m);
    }
    if(out) fclose(out);
    return r;
}
int main(int argc,char**argv){
    if(argc<3){fprintf(stderr,"Usage: cubic MIN_N MAX_N [cert] < fields.dat\n");return 1;}
    double start=omp_get_wtime();
    std::vector<Task> tasks;
    int n,p;
    while(scanf("%d%d",&n,&p)==2)
        if(n>=atoi(argv[1])&&n<=atoi(argv[2])) tasks.push_back({n,u64(p)});
    bool cert=argc>3;
    puts("n,tail,representatives,parity,norm,fano,known,excluded_by_matrix,unresolved,trials,max_trials");
    #pragma omp parallel for schedule(dynamic) ordered
    for(size_t k=0;k<tasks.size();k++){
        auto t=tasks[k];
        Result r;
        switch((t.n+63)/64){
          case 1:r=check<1>(t,cert);break;
          case 2:r=check<2>(t,cert);break;
          case 3:r=check<3>(t,cert);break;
          case 4:r=check<4>(t,cert);break;
          default:std::abort();
        }
        #pragma omp ordered
        {
            printf("%d,%lu,%d,%d,%d,%d,%d,%d,%zu,%d,%d\n",t.n,t.p,r.representatives,r.parity,r.norm,r.fano,r.known,r.rejected,r.unresolved.size(),r.trials,r.maxtries);
            for(auto [i,j]:r.unresolved) fprintf(stderr,"Unresolved n=%d, i=%d, j=%d\n",t.n,i,j);
            fflush(stdout);
            if(t.n%16==0)fprintf(stderr,"n=%d t=%.2fs\n",t.n,omp_get_wtime()-start);
        }
    }
}
