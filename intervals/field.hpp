// GF(2^N), prime N > 64, modulus T^N + tail(T), deg(tail) < 30.
// Build with -O3 -march=native -std=c++20 on a PCLMULQDQ machine.
#pragma once
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <string>
#include <vector>

using U = std::uint64_t;
using V = __uint128_t;
inline V times(U x, U y) {
    return V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),_mm_cvtsi64_si128(y),0));
}
template<int N>
struct Field {
    static constexpr int n=N, W=(N+63)/64, R=N%64;
    static_assert(N>64 && R!=0);
    static inline U tail=0;
    std::array<U,W> c{};
    Field(U x=0) { c[0]=x; }
    bool operator==(const Field&)const=default;
    Field& operator+=(const Field& y){
        for(int i=0;i<W;i++) c[i]^=y.c[i];
        return *this;
    }
    Field operator+(const Field& y)const{Field x=*this; return x+=y;}
    static Field reduce(const U* v) {
        Field z;
        std::copy(v,v+W,z.c.begin());
        z.c.back() &= (U(1)<<R)-1;
        U carry=0;
        for(int i=0;i<W;i++){
            U x=(v[i+W-1]>>R)^(v[i+W]<<(64-R));
            V t=times(x,tail);
            z.c[i]^=U(t)^carry;
            carry=U(t>>64);
        }
        U top=(z.c.back()>>R)^(carry<<(64-R));
        z.c.back()&=(U(1)<<R)-1;
        z.c.front()^=U(times(top,tail));
        return z;
    }
    Field square()const{
        U v[2*W];
        for(int i=0;i<W;i++){
            V t=times(c[i],c[i]);
            v[2*i]=U(t); v[2*i+1]=U(t>>64);
        }
        return reduce(v);
    }
    Field operator*(const Field& y) const {
        U v[2*W]={};
        for(int i=0;i<W;i++){
            U carry=0;
            if(c[i]) for(int j=0;j<W;j++){
                V t=times(c[i],y.c[j]);
                v[i+j]^=carry^U(t); carry=U(t>>64);
            }
            v[i+W]=carry;
        }
        return reduce(v);
    }
    Field fr(int s)const{Field z=*this;while(s-->0) z=z.square();return z;}
    Field pow(int d)const{
        Field z=1; for(int i=std::bit_width(unsigned(d))-1;i>=0;i--){
            z=z.square(); if(d>>i&1) z=z*(*this);
        }
        return z;
    }
    Field inv()const{
        assert(!(*this==0));
        int s=N-1;
        Field z=*this;
        for(int i=std::bit_width(unsigned(s))-2;i>=0;i--){
            z=z*z.fr(s>>(i+1));
            if(s>>i&1) z=z.square()*(*this);
        }
        return z.square();
    }
    Field halftrace()const{
        Field z=*this;
        for(int i=0;i<(N-1)/2;i++)z=z.square().square()+*this;
        return z;
    }
    std::string hex()const{
        std::string s;char buf[24];
        for(int i=W-1;i>=0;i--){std::snprintf(buf,sizeof buf,"%016llx",(unsigned long long)c[i]);s+=buf;}
        return s.substr(std::min(s.size()-1,s.find_first_not_of('0')));
    }
    static bool valid(U d){
        assert(d<(1u<<30));
        if(!(d&1) || (std::popcount(d)&1))return false;
        tail=d;
        return Field(2).fr(N)==2;
    }
    static U find_tail(){
        for(U d=3;;d+=2)if(valid(d))return d;
    }
};
