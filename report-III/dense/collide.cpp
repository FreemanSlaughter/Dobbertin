// The Frobenius-invariant hash is a search heuristic. Every returned collision
// is checked in the field, then independently by verify.py.
#include <algorithm>
#include <cassert>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <chrono>
#include <immintrin.h>
using namespace std;
using U=uint64_t;
using D=__uint128_t;
inline D prod(U a,U b){
    return (D)_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0);
}
inline U reverse_bits(U x){
    x=__builtin_bswap64(x);
    x=((x&0x5555555555555555ULL)<<1)|((x>>1)&0x5555555555555555ULL);
    x=((x&0x3333333333333333ULL)<<2)|((x>>2)&0x3333333333333333ULL);
    return ((x&0x0f0f0f0f0f0f0f0fULL)<<4)|((x>>4)&0x0f0f0f0f0f0f0f0fULL);
}
struct Linear {
    U table[6][256];
    void init(const U* columns){
        for(int w=0;w<6;w++){
            table[w][0]=0;
            for(int v=1;v<256;v++)
                table[w][v]=table[w][v&(v-1)]^columns[8*w+std::countr_zero((unsigned)v)];
        }
    }
    U eval(U x) const {
        return table[0][x&255]^table[1][(x>>8)&255]^table[2][(x>>16)&255]^
            table[3][(x>>24)&255]^table[4][(x>>32)&255]^table[5][x>>40];
    }
};
template<int N,U P,int S> struct Search {
    static constexpr U mask=(1ULL<<N)-1;
    static constexpr unsigned limit=1u<<(N/2);
    static constexpr unsigned block=128;
    Linear frob[N],coords;
    vector<uint32_t> tab;
    static inline U red(D t){
        U t1=(U(t)&mask)^U(prod(t>>N,P));
        return (t1&mask)^U(prod(t1>>N,P));
    }
    static inline U mul(U x,U y){return red(prod(x,y));}
    static U power(U x, U d){
        U v=1;
        while(d){if(d&1)v=mul(v,x);x=mul(x,x);d>>=1;}
        return v;
    }
    static U deriv(U x,U d){return power(x,d)^power(x^1,d);}
    Search():tab(1<<S){
        U F[N][48]={};
        for(int k=0;k<N;k++){
            U z=U(1)<<k;
            for(int i=0;i<N;i++){F[i][k]=z;z=mul(z,z);}
            assert(z==(U(1)<<k));
        }
        for(int i=0;i<N;i++)frob[i].init(F[i]);
        // Squaring rotates the vector of these linear coordinates.
        for(U trial=1;;trial++){
            U h=(trial*0x9e3779b97f4a7c15ULL)&mask;
            U A[48]={}, span[48]={};int rank=0;
            for(int k=0;k<N;k++){
                for(int i=0;i<N;i++) A[k]|=U(std::popcount(h&F[i][k])&1)<<i;
                U z=A[k];while(z){
                    U& s=span[std::countr_zero(z)];
                    if(!s){s=z;rank++;break;}
                    z^=s;
                }
            }
            if(rank==N){coords.init(A);break;}
        }
    }
    bool run(U d,unsigned retry,U& x,U& y,U& iters){
        const U bias=(1ULL<<(N-1))+(U(retry)<<24);
        fill(tab.begin(),tab.end(),0);
        alignas(64) U v[block],w[block];
        alignas(64) uint32_t keys[block];
        for(unsigned base=0;base<limit;base+=block){
            U start=bias+2*base;
            // Representatives are odd, so begin with the bit zero.
            for(unsigned i=0;i<block;i++){
                v[i]=start+2*i; w[i]=v[i]^1;
            }
            for(U e=d&(d-1);e;e&=e-1){
                auto &L=frob[countr_zero(e)];
                U c=L.eval(start);
                for(unsigned i=0;i<block;i++){
                    U f=c^L.table[0][2*i];
                    v[i]=mul(v[i],f);w[i]=mul(w[i],f^1);
                }
            }
            for(unsigned i=0;i<block;i++){
                U a=coords.eval(v[i]^w[i]),b=a&((a<<1)|(a>>(N-1)));
                D t=prod(a,reverse_bits(b)>>(64-N));
                U corr=U(t&mask)^U(t>>N);
                uint32_t key=(corr*0x9e3779b97f4a7c15ULL)>>32;
                keys[i]=key;__builtin_prefetch(&tab[key&((1<<S)-1)],1,1);
            }
            for(unsigned i=0;i<block;i++){
                uint32_t key=keys[i],m=base+i;
                auto& slot=tab[key&((1<<S)-1)];
                auto old=slot;slot=(key&~(limit-1))|m;
                if(old&&!((old^key)&~(limit-1))){
                    x=start+2*i;y=bias+2*(old&(limit-1));
                    U a=v[i]^w[i],b=deriv(y,d);
                    for(int r=0;r<N;r++){
                        if(b==a&&(x^y)>1){
                            assert(deriv(x,d)==deriv(y,d));iters+=m+1;return true;
                        }
                        b=mul(b,b);y=mul(y,y);
                    }
                }
            }
        }
        iters+=limit;return false;
    }
    void solve(U d){
        U x=0,y=0,iters=0;
        assert(d&1);
        unsigned r=0;
        while(!run(d,r++,x,y,iters))assert(r<32);
        printf("%d,%lu,%lu,%lu,%lu,%lu\n",N,P,d,x,y,iters);
        fflush(stdout);
    }
};
int main(){
    int n;
    U d;
    auto start=chrono::steady_clock::now();
    int count=0;
    while(scanf("%d,%lu,%*s",&n,&d)==2){
        switch(n){
        case 37:{static Search<37,63,18> w;w.solve(d);break;}
        case 41:{static Search<41,9,20> w;w.solve(d);break;}
        case 43:{static Search<43,89,21> w;w.solve(d);break;}
        case 47:{static Search<47,33,23> w;w.solve(d);break;}
        }
        if(++count%10==0)fprintf(stderr,"%d %.2fs\n",count,chrono::duration<double>(chrono::steady_clock::now()-start).count());
    }
}
