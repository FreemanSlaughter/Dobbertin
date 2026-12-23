#include "engine.hpp"
#include <algorithm>

#include "subfield.hpp"
template<int N,U P,int W,int S> void scan(int n=N){
    Field field(n,P);
    std::vector<Triple> tasks;
    std::vector<Witness> answers;
    U mask=(1ULL<<n)-1;
    for(int l=(W==4?0:4);l<(W==4?1:n);l++)
    for(int k=3;k<(l?l:n);k++)for(int j=2;j<k;j++)for(int i=1;i<j;i++){
        U d=1+(1ULL<<i)+(1ULL<<j)+(1ULL<<k)+(l?(1ULL<<l):0);
        auto rot=[&](int s){return ((d>>s)|(d<<(n-s)))&mask;};
        if(d>rot(i)||d>rot(j)||d>rot(k)||(l&&d>rot(l)))continue;
        if(d==57 && n%3)continue;
        if(d==241)continue;
        tasks.push_back({i,j,k,l});
        answers.push_back(small(d,n));
    }
    int missed=0;
    U total=0;double start=omp_get_wtime();
    fprintf(stderr,"n=%d w=%d total=%zu full=%zu\n",N,W,tasks.size(),
        size_t(std::count_if(answers.begin(),answers.end(),[](auto a){return !a.m;})));
    #pragma omp parallel
    {
        std::vector<uint32_t> tab(1<<S);
        #pragma omp for schedule(dynamic,1)
        for(size_t i=0;i<tasks.size();i++){
            if(answers[i].m)continue;
            auto& t=tasks[i];
            for(int retry=0;retry<8&&!t.trials;retry++)field.search<N,P,W,S>(t,tab.data(),retry);
            answers[i]={N,P,t.x,t.y};
        }
    }
    for(size_t r=0;r<tasks.size();r++){
        auto t=tasks[r];auto a=answers[r];
        if((a.x^a.y)<=1)missed++;
        printf("%d,%d,%d,%lu,%d,%d,%d,%d,%lu,%lu\n",N,W,a.m,a.p,t.i,t.j,t.k,t.l,a.x,a.y);
        total+=t.trials;
    }
    fflush(stdout);
    fprintf(stderr,"n=%d w=%d orbits=%zu missed=%d full-trials=%lu seconds=%.2f\n",N,W,tasks.size(),missed,total,omp_get_wtime()-start);
}
int main(){
    scan<35,5,5,17>();
    scan<39,17,5,19>();
    scan<45,27,4,20>();
    scan<45,27,5,20>();
}
