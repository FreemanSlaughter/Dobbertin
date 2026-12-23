// Find derivative collisions for binary weight four and five by comparing Frobenius orbits.
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
#include <immintrin.h>
#include <omp.h>
using U=uint64_t;
using D=__uint128_t;
inline D prod(U a,U b){
    return (D)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
}
inline U reverse(U x){
    x=__builtin_bswap64(x);
    x=((x&0x5555555555555555ULL)<<1)|((x>>1)&0x5555555555555555ULL);
    x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
    x=((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
    return x;
}
struct Linear {
    U table[8][256];
    void init(const U* columns,int words){
        for(int w=0;w<words;w++){
            table[w][0]=0;
            for(int v=1;v<256;v++)
                table[w][v]=table[w][v&(v-1)]^columns[8*w+std::countr_zero((unsigned)v)];
        }
    }
    U eval3(U x) const {
        return table[0][x&255]^table[1][(x>>8)&255]^table[2][(x>>16)&255];
    }
    U eval4(U x)const{return eval3(x)^table[3][(x>>24)&255];}
    U eval6(U x) const {
        return eval3(x)^table[3][(x>>24)&255]^table[4][(x>>32)&255]^table[5][(x>>40)&255]^table[6][(x>>48)&255]^table[7][x>>56];
    }
};

struct Triple {int i,j,k,l; U x=0,y=0; int trials=0;};
struct Field {
    int n; U p,mask;
    Linear frob[64], coords;
    U reduce(D t) const {
        D s=prod(U(t>>n),p)^U(t&mask);
        return U(prod(U(s>>n),p))^U(s&mask);
    }
    U sq(U x) const {return reduce(prod(x,x));}
    Field(int n,U p):n(n),p(p),mask((U(1)<<n)-1){
        if(n<18||n>59||p>=256)std::abort();
        U F[64][64]={};
        for(int k=0;k<n;k++){
            U z=U(1)<<k;
            for(int i=0;i<n;i++){F[i][k]=z;z=sq(z);}
            if(z!=(U(1)<<k))std::abort();
        }
        for(int i=0;i<n;i++)frob[i].init(F[i],8);
        // Coordinates z -> (h(z^(2^r)))_r for a linear functional h.
        for(U trial=1;;trial++){
            U h=(trial*0x9e3779b97f4a7c15ULL)&mask;
            U A[64]={}, span[64]={};int rank=0;
            for(int k=0;k<n;k++){
                for(int i=0;i<n;i++) A[k]|=U(std::popcount(h&F[i][k])&1)<<i;
                U z=A[k];while(z){
                    U& s=span[std::countr_zero(z)];
                    if(!s){s=z;rank++;break;}
                    z^=s;
                }
            }
            if(rank==n){coords.init(A,8);break;}
        }
    }
    // Cyclic correlation of the bit vector with the vector of adjacent products.
    // Squaring a field element rotates both vectors, preserving the correlation.
    U key(U z) const {
        U a=coords.eval6(z);
        U b=a&((a<<1)|(a>>(n-1)));
        D t=prod(a,reverse(b)>>(64-n));
        U c=U(t&mask)^U(t>>n);
        c^=c>>21; c*=0x9e3779b97f4a7c15ULL;
        return c^(c>>33);
    }

    template<int N,U P> static inline U reduce_fast(D t){
        constexpr U mask=(1ULL<<N)-1;
        U h=t>>N;
        U t1=(U(t)&mask)^U(prod(h,P));
        return (t1&mask)^U(prod(t1>>N,P));
    }
    template<int N, U P, int W, int S> void search(Triple& t, U* tab, int retry) const {
        const Linear &A=frob[t.i], &B=frob[t.j], &C=frob[t.k],&H=frob[t.l];
        constexpr U mask=(1ULL<<N)-1;
        const U bias=(1ULL<<(N-1)) + (U(retry)<<32);
        const U e=A.eval6(bias),f=B.eval6(bias),g=C.eval6(bias),h=H.eval6(bias);
        auto deriv=[&](U x){
            U u=A.eval4(x)^e, v=B.eval4(x)^f, w=C.eval4(x)^g;
            U a=reduce_fast<N,P>(prod(x,u)), b=reduce_fast<N,P>(prod(v,w));
            auto r=prod(a,b),s=prod(a^x^u^1,b^v^w^1);
            if constexpr(W==4) return reduce_fast<N,P>(r^s);
            U j=reduce_fast<N,P>(r^s);
            return reduce_fast<N,P>(prod(j,H.eval4(x)^h)^s);
        };
        std::fill_n(tab,1<<S,U(0));
        constexpr int width=(N+1)/2-1;
        constexpr U mod=(1<<width)-1;
        constexpr int block=64;
        alignas(64) U keys[block];
        for(unsigned base=0;base<=mod;base+=block){
            for(unsigned ix=0;ix<block;ix++){
                U x=bias+((base+ix)<<1),d=deriv(x);
                U a=coords.eval6(d),b=a&((a<<1)|(a>>(N-1)));
                D c=prod(a,reverse(b)>>(64-N));
                U corr=U(c&mask)^U(c>>N);
                U k=(corr*0x9e3779b97f4a7c15ULL); k^=k>>33;
                keys[ix]=k;
                __builtin_prefetch(tab+(k&((1<<S)-1)),1,1);
            }
            for(unsigned ix=0;ix<block;ix++){
                unsigned m=base+ix;
                U key=keys[ix];
                auto& slot=tab[key&((1<<S)-1)];
                auto old=slot;slot=(key&~mod)|m;
                if(old&&!((old^key)&~mod)){
                    U x=bias+2*m,d=deriv(x);
                    U y=bias+2*(old&mod), b=deriv(y);
                    for(int r=0;r<N;r++){
                        if(b==d && (x^y)>1){
                            t.x=x;t.y=y;t.trials=m;return;
                        }
                        b=reduce_fast<N,P>(prod(b,b));y=reduce_fast<N,P>(prod(y,y));
                    }
                }
            }
        }
    }
};
