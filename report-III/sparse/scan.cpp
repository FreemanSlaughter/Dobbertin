#include "engine.hpp"
#include <algorithm>
template<int N,U P,int W,int S> void scan(int first,int length){
    const int n=N;
    Field field(n,P);
    std::vector<Triple> tasks;
    U mask=(1ULL<<n)-1;
    for(int l=(W==4?0:4);l<(W==4?1:n);l++)
    for(int k=3;k<(l?l:n);k++)for(int j=2;j<k;j++)for(int i=1;i<j;i++){
        U d=1+(1ULL<<i)+(1ULL<<j)+(1ULL<<k)+(l?(1ULL<<l):0);
        auto rot=[&](int s){return ((d>>s)|(d<<(n-s)))&mask;};
        if(d>rot(i)||d>rot(j)||d>rot(k)||(l&&d>rot(l)))continue;
        if(d==57 && n%3)continue;
        if(d==241)continue;
        tasks.push_back({i,j,k,l});
    }
    int count=0,missed=0;
    U total=0;double start=omp_get_wtime();
    int hi=std::min<int>(tasks.size(),first+length);
    #pragma omp parallel
    {
        std::vector<uint32_t> tab(1<<S);
        #pragma omp for schedule(dynamic,1) ordered
        for(int i=first;i<hi;i++){
            auto& t=tasks[i];
            for(int retry=0;retry<8 && !t.trials;retry++)field.search<N,P,W,S>(t,tab.data(),retry);
            #pragma omp ordered
            {
                count++;total+=t.trials?t.trials:(1ULL<<(N/2));
                if(!t.trials)missed++;
                printf("%d,%d,%lu,%d,%d,%d,%d,%lu,%lu,%d\n",N,W,P,t.i,t.j,t.k,t.l,t.x,t.y,t.trials);
                if(count%100==0){fflush(stdout);fprintf(stderr,"%d/%zu: %lu trials, %d missing, %.2fs\n",count,tasks.size(),total,missed,omp_get_wtime()-start);}
            }
        }
    }
    fprintf(stderr,"n=%d s=%d, orbits=%d/%zu missed=%d trials=%lu seconds=%.2f\n",N,S,count,tasks.size(),missed,total,omp_get_wtime()-start);
}
int main(int argc,char**argv){
    int n=atoi(argv[1]),first=argc>2?atoi(argv[2]):0,length=argc>3?atoi(argv[3]):1000000;
    switch(n){
        case 47:scan<47,33,4,21>(first,length);break;
        case 37:scan<37,63,5,18>(first,length);break;
        case 41:scan<41,9,5,19>(first,length);break;
    }
}
