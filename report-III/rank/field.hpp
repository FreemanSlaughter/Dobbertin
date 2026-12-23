#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
#ifdef __PCLMUL__
#include <immintrin.h>
#endif
using namespace std;
using I=int64_t;
using U=uint64_t;
using Z=uint32_t;
void require(bool ok,const char* error){if(!ok)throw runtime_error(error);}
I mod(I x,I y){I z=x%y;return z<0?z+y:z;}
I rot(I d,int n){
    const I M=(I(1)<<n)-1;
    d=mod(d,M); I v=d;
    for(int i=1;i<n;i++){v=(v*2)%M;d=min(d,v);}
    return d;
}
I inverse(I a,I m){
    I r=m,v=0,w=1;
    while(a){
        I q=r/a;
        r-=q*a;swap(r,a); v-=q*w;swap(v,w);
    }
    require(r==1,"not invertible");
    return mod(v,m);
}
set<I> standard(int n){
    const I M=(I(1)<<n)-1;
    set<I> out;
    auto add=[&](I d){
        out.insert(rot(d,n));
        if(n&1)out.insert(rot(inverse(d,M),n));
    };
    for(int i=1;i<n;i++)if(gcd(i,n)==1){
        add((I(1)<<i)+1);
        add(mod((I(1)<<(2*i%n))-(I(1)<<i)+1,M));
    }
    if(n&1){
        int t=n/2;
        add((I(1)<<t)+3);
        add((I(1)<<t)+(I(1)<<((t&1)?(3*t+1)/2:t/2))-1);
        add((I(1)<<(n-1))-1);
    }
    if(n%5==0)add(M/((I(1)<<(n/5))-1)-2);
    return out;
}
vector<Z> factors(Z x){
    vector<Z> v;
    for(Z p=2;p<=x/p;p++)if(!(x%p)){
        v.push_back(p);
        do x/=p;while(!(x%p));
    }
    if(x>1)v.push_back(x);
    return v;
}
U clprod(Z a,Z b){
#ifdef __PCLMUL__
    return _mm_cvtsi128_si64(_mm_clmulepi64_si128(_mm_cvtsi32_si128(a),_mm_cvtsi32_si128(b),0));
#else
    U c=0;
    while(b){c^=U(a)<<countr_zero(b);b&=b-1;}
    return c;
#endif
}
struct Field{
    int m;
    Z q,M,N,p;
    Field(int n):m(n),q(1u<<n),M(q-1),N(q+1){
        static constexpr Z P[]={0,0,0,0,0,0,0,3,27,3,9,5,9,27,33,3,43,9,9,39,9,5,3,33,27,9,27,39,3,5,3,9};
        require(7<=m&&m<=30,"unsupported dimension");
        p=P[m];
        require(2*(bit_width(p)-1)<=m,"insufficient reduction");
    }
    Z mul(Z a,Z b)const{
        U t=clprod(a,b);
        t=(t&M)^clprod(t>>m,p);
        return (t&M)^clprod(t>>m,p);
    }
    Z power(Z x,Z e)const{
        Z z=1;
        for(;e;e>>=1,x=mul(x,x))if(e&1)z=mul(z,x);
        return z;
    }
    Z primitive()const{
        auto f=factors(M);
        for(Z a=2;a<q;a++){
            if(power(a,M)!=1)continue;
            bool ok=true;
            for(Z p:f)if(power(a,M/p)==1)ok=false;
            if(ok)return a;
        }
        throw runtime_error("no primitive element");
    }
    // C_j = gamma^j + gamma^(-j), c=C_1, by the doubling identities.
    Z C(Z c,Z j)const{
        Z a=0,b=c;
        for(int k=int(bit_width(j))-1;k>=0;k--){
            Z t=mul(a,b)^c;
            if(j>>k&1){a=t;b=mul(b,b);}
            else {b=t;a=mul(a,a);}
        }
        return a;
    }
    Z generator_trace()const{
        auto f=factors(N);
        for(Z c=1;c<q;c++){
            if(C(c,N)!=0)continue;
            bool ok=true;
            for(Z p:f)if(C(c,N/p)==0)ok=false;
            if(ok)return c;
        }
        throw runtime_error("no torus generator");
    }
};
// Compute alpha^j for 0 <= j < M using two short power tables.
struct Powers {
    const Field& F;
    int w;
    Z base;
    vector<Z> low,high;
    Powers(const Field& f,Z a):F(f),w(f.m/2),base(1u<<w),low(base),high(f.q/base){
        Z x=1;
        for(auto& z:low){z=x;x=F.mul(x,a);}
        Z y=1;
        for(auto& z:high){z=y;y=F.mul(y,x);}
    }
    Z operator()(Z j)const{
        return F.mul(low[j&(base-1)],high[j>>w]);
    }
    Z scaled(Z j,Z e)const{
        U t=U(j)*e;
        Z v=(t&F.M)+(t>>F.m);
        return (*this)(v>=F.M?v-F.M:v);
    }
};
