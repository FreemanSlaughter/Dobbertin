// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -std=c++20 -O3 -march=native coordinates.cpp -o coordinates
// ./coordinates > C31.bin
#include "common.hpp"
#include <algorithm>
#include <sys/mman.h>
#include <bit>
constexpr I cells=1<<25,block=2048;
alignas(2097152) U marked[cells];
alignas(2097152) I offsets[cells];
alignas(2097152) I indices[K],logs[K];
inline I rank31(I y){
    return offsets[y>>6]+std::popcount(marked[y>>6]&((U(1)<<(y&63))-1));
}
int main(){
    double start=seconds();
    madvise(marked,sizeof(marked),MADV_HUGEPAGE);
    madvise(offsets,sizeof(offsets),MADV_HUGEPAGE);
    madvise(logs,sizeof(logs),MADV_HUGEPAGE);
    madvise(indices,sizeof(indices),MADV_HUGEPAGE);
    Table p;
    I b=1;
    for(I j=0;j<K;j++){
        I y=p.value(b)^1;
        indices[j]=y;
        marked[y>>6]|=U(1)<<(y&63);
        b=product(b,g);
    }
    check(b==M-1);
    I size=0;
    for(I j=0;j<cells;j++){
        offsets[j]=size;
        size+=std::popcount(marked[j]);
    }
    check(size==K);
    fprintf(stderr,"targets %.3f\n",seconds()-start);
    I x=1;
    for(I j=0;j<M;j+=block){
        I words[block],len=std::min(block,M-j);
        for(I l=0;l<len;l++){
            words[l]=x;
            __builtin_prefetch(marked+(x>>6),0,1);
            x=timesX(x);
        }
        for(I l=0;l<len;l++){
            I y=words[l];
            if((marked[y>>6]>>(y&63))&1)logs[rank31(y)]=j+l;
        }
        if((j&((1<<29)-1))==0)fprintf(stderr,"prefix %u %.3f\n",j,seconds()-start);
    }
    check(x==1);
    for(auto& y:indices){
        I t=logs[rank31(y)];
        check(p.value(t)==y);
        y=t;
    }
    fprintf(stderr,"verified %u coordinates in %.3f CPU seconds\n",K,seconds()-start);
    check(fwrite(indices,sizeof(I),K,stdout)==K && !fflush(stdout));
}
