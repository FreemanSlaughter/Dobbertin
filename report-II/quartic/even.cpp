#include "engine.hpp"
#include <algorithm>
#include <unordered_map>

// Try a collision on the subfield of index 2 before the full field.
bool restrict_test(const Field& K, Triple& t){
    std::unordered_map<U,U> values;
    for(int r=0;r<16384;r++){
        U x=2*r;
        auto f=[&](U z){
            U a=K.frob[t.i%K.n].eval3(z);
            U b=K.frob[t.j%K.n].eval3(z);
            U c=K.frob[t.k%K.n].eval3(z);
            U u=K.reduce(prod(z,a)),v=K.reduce(prod(b,c));
            return K.reduce(prod(u,v));
        };
        U d=f(x)^f(x+1);
        auto [it,ok]=values.emplace(d,x);
        if(!ok){t.x=x;t.y=it->second;t.trials=r+1;return true;}
    }
    return false;
}

int main(){
    puts("n,m,p,i,j,k,x,y,trials");
    double start=omp_get_wtime();
    int n,p,T[49]={};
    while(scanf("%d%d",&n,&p)==2)T[n]=p;
    for(n=36;n<=48;n+=2){
        if(!T[n])continue;
        Field K(n/2,T[n/2]),F(n,T[n]);
        U mask=(1ULL<<n)-1;
        int sub=0,tiny=0,miss=0;
        std::vector<Triple> tasks;
        auto emit=[&](int m,int tail,Triple t){
            printf("%d,%d,%d,%d,%d,%d,%lu,%lu,%d\n",n,m,tail,t.i,t.j,t.k,t.x,t.y,t.trials);
        };
        for(int k=3;k<n;k++)for(int j=2;j<k;j++)for(int i=1;i<j;i++){
            U d=1+(1ULL<<i)+(1ULL<<j)+(1ULL<<k);
            auto rot=[&](int s){return ((d>>s)|(d<<(n-s)))&mask;};
            if(d>rot(i)||d>rot(j)||d>rot(k))continue;
            if(d==57 && n%3)continue;
            Triple t{i,j,k};
            if(d%3){
                t.x=0;t.y=2;t.trials=1;emit(2,3,t);tiny++;
            } else if(restrict_test(K,t)){
                emit(n/2,T[n/2],t);sub++;
            } else tasks.push_back(t);
        }
        std::vector<U> tab(1<<std::min(22,(n-1)/2));
        for(auto& t:tasks){
            F.search(t,tab,std::min(22,(n-1)/2));
            if(!t.trials)miss++;
            emit(n,T[n],t);
        }
        fflush(stdout);
        fprintf(stderr,"n=%d, parity=%d, sub=%d, full=%zu, missed=%d, t=%.2f\n",n,tiny,sub,tasks.size(),miss,omp_get_wtime()-start);
    }
}
