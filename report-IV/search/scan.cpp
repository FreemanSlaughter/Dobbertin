/* Exact rank of selected exponent classes at odd prime dimensions.
   Usage: echo '23 47' | ./scan; stdin format n d, sorted by n. */
#include "field.hpp"
#include <omp.h>
#include <iostream>
#include <map>
template<int n,int p> struct Scan {
    static constexpr Z q=1u<<n,M=q-1,base=1u<<(n/2),len=(q/2-1)/n;
    Z lo[base],hi[q/base],normal[4][256]={};
    vector<pair<Z,Z>> inputs;
    inline Z mul(Z a,Z b) const {
        U u=clprod(a,b);
        u=(u&M)^clprod(u>>n,p);
        return (u&M)^clprod(u>>n,p);
    }
    inline Z power(Z a,Z b) const {
        Z x=1;for(;b;b>>=1,a=mul(a,a))if(b&1)x=mul(x,a);return x;
    }
    inline Z coord(Z x) const{
        return normal[0][x&255]^normal[1][(x>>8)&255]^normal[2][(x>>16)&255]^normal[3][x>>24];
    }
    inline U powerraw(U w) const{
        Z j=(w&M)+(w>>n);
        if(j>=M)j-=M;
        return clprod(lo[j&(base-1)],hi[j>>(n/2)]);
    }
    static inline Z canonical(Z x){
        // Start at the first 1 after a 0. Resolve ties by
        // lexicographically maximizing the remaining cyclic word.
        U u=x|(U(x)<<n);
        Z c=x&~(u>>(n-1)); // predecessor zero
        for(int i=1;c&(c-1);i++){
            Z t=c&(u>>i);
            if(t)c=t;
        }
        return (u>>(1+countr_zero(c)))&((1u<<(n-2))-1);
    }
    void gen(int used,int period,Z x,Z h,vector<Z>& logarithm){
        if(used==n){
            if(period==n && h<=n/2){
                Z z=mul(lo[x&(base-1)],hi[x>>(n/2)]);
                Z a=M-logarithm[z^1],b=a+x;
                inputs.emplace_back(a,b>=M?b-M:b);
            }
            return;
        }
        Z bit=(x>>(period-1))&1;
        gen(used+1,period,2*x+bit,h+bit,logarithm);
        if(!bit)gen(used+1,used+1,2*x+1,h+1,logarithm);
    }
    void prepare(){
        // For prime n the field test and absence of a linear factor suffice.
        require(power(2,q)==2 && (popcount(Z(p))%2)==0 && (p&1),"field");
        auto f=factors(M);
        Z alpha=2;
        while(true){
            bool ok=true;
            for(Z t:f)if(power(alpha,M/t)==1)ok=false;
            if(ok)break;
            alpha++;
        }
        require(power(alpha,M)==1,"primitive");
        Z x=1;
        for(auto&v:lo){v=x;x=mul(x,alpha);}
        Z y=1;
        for(auto&v:hi){v=y;y=mul(y,x);}
        // Normal coordinates via h(x),h(x^2),...,h(x^(2^(n-1))).
        Z mask=0;
        while(true){
            mask++;
            Z piv[n]={},rank=0;
            for(int j=0;j<n;j++){
                Z r=1u<<j,z=0;
                for(int i=0;i<n;i++){z|=(popcount(r&mask)&1)<<i;r=mul(r,r);}
                while(z){
                    Z&v=piv[countr_zero(z)];
                    if(v)z^=v;else{v=z;rank++;break;}
                }
            }
            if(rank==n)break;
        }
        for(int j=0;j<4;j++)for(Z k=0;k<256;k++){
            Z r=(k<<(8*j))&M,z=0;
            for(int i=0;i<n;i++){z|=(popcount(r&mask)&1)<<i;r=mul(r,r);}
            normal[j][k]=z;
        }
        require(coord(1)==M,"normal coordinates");
        vector<Z> logarithm(q);
        #pragma omp parallel for schedule(static)
        for(int k=0;k<int(q/base);k++){
            for(Z j=0;j<base;j++) if(Z(k)*base+j!=M)
                logarithm[mul(lo[j],hi[k])]=Z(k)*base+j;
        }
        inputs.reserve(len);
        gen(0,1,0,0,logarithm);
        require(inputs.size()==len,"orbit count");
        fprintf(stderr,"n=%d alpha=%u mask=%u inputs=%u\n",n,alpha,mask,len);
    }
    __attribute__((noinline)) Z rank(U d) const{
        vector<U> bits(((q>>2)+63)/64);
        Z special=2; // bit 1 for derivative 1, bit 0 for derivative 0
        for(auto [a,b]:inputs){
            U u=powerraw(a*d)^powerraw(b*d);
            u=(u&M)^clprod(u>>n,p);
            Z x=(u&M)^clprod(u>>n,p);
            if(x<=1){special^=1u<<x;continue;}
            Z id=canonical(coord(x));
            bits[id>>6]^=U(1)<<(id&63);
        }
        Z r=0;
        for(U a:bits)r+=popcount(a);
        return n*r+popcount(special);
    }
    void run(const vector<Z>& ds){
        double tic=omp_get_wtime();
        prepare();
        fprintf(stderr,"preparation %.2fs\n",omp_get_wtime()-tic);
        vector<Z> vals(ds.size());
        for(size_t lo=0;lo<ds.size();){
            size_t hi=min(lo+size_t(32),ds.size());
            #pragma omp parallel for schedule(dynamic)
            for(size_t i=lo;i<hi;i++) vals[i]=rank(ds[i]);
            for(size_t i=lo;i<hi;i++){
                require(!(vals[i]&1) && vals[i]<=q/2,"bad rank");
                printf("%d,%u,%u\n",n,ds[i],vals[i]);
            }
            fflush(stdout);
            lo=hi;
            if(n>=29 || lo%1024==0 || lo==ds.size())
                fprintf(stderr,"%zu/%zu %.2fs\n",lo,ds.size(),omp_get_wtime()-tic);
        }
    }
};
int main(){
    map<Z,vector<Z>> tasks;
    Z n,d;
    while(cin>>n>>d)tasks[n].push_back(d);
    puts("n,d,rank");
    for(auto&[m,ds]:tasks){
        switch(m){
        case 11:Scan<11,5>().run(ds);break;
        case 23:Scan<23,33>().run(ds);break;
        case 29:Scan<29,5>().run(ds);break;
        case 31:Scan<31,9>().run(ds);break;
        default:require(false,"dimension");
        }
    }
}
