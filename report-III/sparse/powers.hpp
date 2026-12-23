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
