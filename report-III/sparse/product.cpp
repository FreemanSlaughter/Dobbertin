#include "wide.hpp"
#include <algorithm>
template<int N,U P,int S> void test(int lo,int hi){
    Field field(N,P);
    std::vector<Triple> tasks;
    for(int j=2;j<=N/2;j++)for(int i=1;i<j;i++){
        tasks.push_back({i,j,i+j,0});
    }
    U total=0;
    int count=0;
    double start=omp_get_wtime();
    hi=std::min<int>(hi,tasks.size());
    #pragma omp parallel
    {
        std::vector<U> tab(1<<S);
        #pragma omp for schedule(dynamic,1)
        for(int k=lo;k<hi;k++){
            auto& t=tasks[k];
            for(int r=0;r<8&&!t.trials;r++)field.search<N,P,4,S>(t,tab.data(),r);
            #pragma omp critical
            {
                count++;total+=t.trials;
                if(count%10==0)fprintf(stderr,"%d %lu %.2f\n",count,total,omp_get_wtime()-start);
                if(!t.trials)fprintf(stderr,"unresolved %d %d\n",t.i,t.j);
            }
        }
    }
    for(int k=lo;k<hi;k++){
        const auto& t=tasks[k];
        printf("%d,%lu,%d,%d,%lu,%lu\n",N,P,t.i,t.j,t.x,t.y);
    }
    fprintf(stderr,"%d tested %lu trials %.2fs\n",count,total,omp_get_wtime()-start);
}
int main(int argc,char**argv){
    int lo=argc>1?atoi(argv[1]):0,hi=argc>2?atoi(argv[2]):10000;
    test<53,71,24>(lo,hi);
}
