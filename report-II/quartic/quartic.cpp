#include "engine.hpp"
int main(){
    puts("n,p,i,j,k,x,y,trials");
    double start=omp_get_wtime();
    int n,p;
    while(scanf("%d%d",&n,&p)==2){
        Field field(n,p);std::vector<Triple> tasks;
        U mask=(1ULL<<n)-1;
        for(int k=3;k<n;k++)for(int j=2;j<k;j++)for(int i=1;i<j;i++){
            U d=1+(1ULL<<i)+(1ULL<<j)+(1ULL<<k);
            auto rot=[&](int s){return ((d>>s)|(d<<(n-s)))&mask;};
            if(d>rot(i)||d>rot(j)||d>rot(k))continue;
            if(d==57 && n%3)continue;
            tasks.push_back({i,j,k});
        }
        int bits=(n-1)/2;
        #pragma omp parallel
        {
            std::vector<U> tab(1<<bits);
            #pragma omp for schedule(dynamic)
            for(size_t i=0;i<tasks.size();i++) field.search(tasks[i],tab,bits);
        }
        int missed=0;U total=0;
        for(auto t:tasks){
            printf("%d,%d,%d,%d,%d,%lu,%lu,%d\n",n,p,t.i,t.j,t.k,t.x,t.y,t.trials);
            total+=t.trials;
            if(!t.trials){missed++;fprintf(stderr,"missed %d %d %d %d\n",n,t.i,t.j,t.k);}
        }
        fflush(stdout);
        fprintf(stderr,"n=%d, orbits tested=%zu, unresolved=%d trials=%lu t=%.2f\n",n,tasks.size(),missed,total,omp_get_wtime()-start);
    }
}
