// g++ -O3 -march=native -fopenmp -std=c++20 bounded.cpp -o bounded
// ./bounded > bounded.csv
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <string>
#include <vector>
#include <immintrin.h>
#include <omp.h>
using namespace std;
using U=uint64_t;
using V=__uint128_t;
constexpr int M=1023;
inline V cl(U a,U b){
    return (V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
}
string dec(V x) {
    string s; do{s+=char('0'+x%10);x/=10;}while(x);
    reverse(s.begin(),s.end());return s;
}
struct Row{int n,d,m; U p; V x=0,y=0; int attempts=0;};
template<class E> struct Field {
    int n;
    U p;
    E mask;
    inline E mul(E a,E b)const{
        V v=cl(U(a),U(b));
        if constexpr(sizeof(E)==8){
            v=E(v&mask)^cl(U(v>>n),p);
            return E(v&mask)^U(cl(U(v>>n),p));
        }else{
            // n=67. Fold the high terms of a*b first at position 128.
            V cross=cl(U(a),b>>64)^cl(U(b),a>>64);
            U high=(cross>>64)^U(cl(a>>64,b>>64));
            v^=(cross<<64)^ (cl(high,p)<<61);
            v=(v&mask)^cl(v>>67,p);
            return (v&mask)^cl(v>>67,p);
        }
    }
    inline E sq(E a)const{return mul(a,a);}
    E pow(E a,int e)const{
        E r=1;while(e){if(e&1)r=mul(r,a);e>>=1;if(e)a=sq(a);}return r;
    }
    E inv(E a)const{
        // Polynomial extended Euclidean algorithm.
        assert(a);
        [[maybe_unused]] E original=a;
        E b=(E(1)<<n)^p, x=1,y=0;
        auto top=[](E v)->int {
            if constexpr(sizeof(E)>8)if(v>>64)return 127-countl_zero(U(v>>64));
            return 63-countl_zero(U(v));
        };
        int i=top(a),j=n;
        while(a!=1){
            if(i<j){swap(a,b);swap(x,y);swap(i,j);}
            a^=b<<(i-j);x^=y<<(i-j);
            assert(a);i=top(a);
        }
        assert(mul(x,original)==1);
        return x;
    }
    E halftrace(E a)const{
        // For trace-zero a in odd degree, this solves y^2+y=a.
        E r=a;for(int j=1;j<n;j+=2)r=sq(sq(r))^a;return r;
    }
    bool test()const{
        E x=2;for(int i=0;i<n;i++)x=sq(x);return x==2;
    }
    E D(E x,int d)const{return pow(x,d)^pow(x^1,d);}
    // G_d(Y) has coefficient binom(d-1-i,i) mod 2 at degree i.
    // Y^m = (constant) + sum_{j in indices} Y^j modulo G_d(Y)+v.
    int trial(int d,int m,E x,const vector<int>& indices,E& y)const{
        E c=D(x,d)^1;
        E a[M+1]={},b[M+1]={},power[2*M+1]={};
        a[m]=1;a[0]=c;for(int j:indices)a[j]=1;
        power[1]=1;b[1]=1;
        for(int l=1;l<n;l++){
            for(int j=m-1;j>0;j--){
                power[2*j]=sq(power[j]);power[2*j-1]=0;
            }
            power[0]=sq(power[0]);
            for(int j=2*m-2;j>=m;j--){
                E v=power[j];if(!v)continue;
                E *dst=power+j-m;
                for(int k:indices)dst[k]^=v;
                dst[0]^=mul(c,v);
            }
            for(int j=0;j<m;j++)b[j]^=power[j];
        }
        // GCD with trace polynomial. Its roots are the trace-zero Y's.
        E *h=a,*g=b;
        int H=m,G=m-1;
        while(true){
            while(G>=0&&!g[G])G--;
            if(G<0)break;
            if(G<=1)return G;
            E inv_lc=inv(g[G]);
            for(int j=H;j>=G;j--){
                E v=mul(h[j],inv_lc);
                E *dst=h+j-G;
                for(int k=0;k<G;k++)dst[k]^=mul(g[k],v);
            }
            swap(h,g);H=G;G=H-1;
        }
        if(H==2){
            // The coefficient of Y in the monic gcd is the sum of
            // x^2+x and the unique other trace-zero derivative input.
            E other=mul(h[1],inv(h[2]))^x^sq(x);
            y=halftrace(other);
            if((x^y)<2||y>mask||D(y,d)!=D(x,d))abort();
        }
        return H;
    }
    void run(Row& r)const{
        vector<int> indices;
        for(int j=1;j<r.m;j++)if((j&(r.d-1-j))==j)indices.push_back(j);
        U seed=U(r.n)*123456789+r.d;
        for(int i=0;i<48;i++){
            seed^=seed<<13;seed^=seed>>7;seed^=seed<<17;
            E x=i==0?2:((E(seed)&mask)|2),y=0;
            int c=trial(r.d,r.m,x,indices,y);
            if(c==2){r.x=x;r.y=y;r.attempts=i+1;return;}
            if(c<1)abort();
        }
        fprintf(stderr,"miss n=%d d=%d\n",n,r.d);
    }
};
bool skip(int d){
    // Exclude only the literal Gold, Kasami and single-run integers.
    for(int j=1;j<=11;j++){
        int a=1<<j;
        if(d==a+1||d==a*a-a+1||d==a-1)return true;
    }
    return false;
}
int main(int argc,char**argv){
    int limit=argc>1?atoi(argv[1]):M;
    vector<Row> jobs;
    double start=omp_get_wtime();
    for(int n:{29,31,37,41,43,47,53,59,61,67}){
        // n is prime. p odd with even Hamming weight excludes linear
        // factors, so T^(2^n)=T modulo T^n+p certifies irreducibility.
        U p;
        for(p=3;p<65536;p+=2)if(!(popcount(p)&1)){
            if(n<64?Field<U>{n,p,(U(1)<<n)-1}.test():Field<V>{n,p,(V(1)<<n)-1}.test())break;
        }
        if(p>=65536||2*bit_width(p)>=n)abort();
        fprintf(stderr,"n=%d p=%lu\n",n,p);
        for(int m=1;m<=limit;m++){
            int d=2*m+1;
            if(!skip(d))jobs.push_back({n,d,m,p});
        }
    }
    int count=0;
    #pragma omp parallel for schedule(dynamic,1) num_threads(3)
    for(int i=0;i<(int)jobs.size();i++){
        auto &r=jobs[i];
        if(r.n<64)Field<U>{r.n,r.p,(U(1)<<r.n)-1}.run(r);
        else Field<V>{r.n,r.p,(V(1)<<r.n)-1}.run(r);
        #pragma omp critical
        {
            if(++count%250==0)fprintf(stderr,"%d/%zu in %.3fs\n",count,jobs.size(),omp_get_wtime()-start);
        }
    }
    puts("n,d,p,x,y");
    int misses=0,total=0,worst=0;
    for(auto&r:jobs){
        if(!r.attempts){misses++;continue;}
        total+=r.attempts;worst=max(worst,r.attempts);
        printf("%d,%d,%lu,%s,%s\n",r.n,r.d,r.p,dec(r.x).c_str(),dec(r.y).c_str());
    }
    fprintf(stderr,"rows=%zu misses=%d trials=%d worst=%d seconds=%.3f\n",jobs.size(),misses,total,worst,omp_get_wtime()-start);
    return misses>0;
}
