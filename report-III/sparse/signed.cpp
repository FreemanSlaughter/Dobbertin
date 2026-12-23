// Signed sparse search d = 2^a+2^b-1.
#include "engine.hpp"
#include "powers.hpp"
#include "subfield.hpp"
#include <map>
struct Pair { int a,b; U d; Witness answer; };
template<int N,U P,int S> struct Search:Field {
    Search():Field(N,P){}
    static constexpr unsigned width=N/2;
    static constexpr unsigned count=1u<<width;
    static constexpr unsigned mod=count-1;
    static constexpr U mask=(1ULL<<N)-1;
    static U red(D x){return Field::reduce_fast<N,P>(x);}
    static U mul(U a,U b){return red(prod(a,b));}
    static U inv(U x){
        U y=1;
        for(U k=mask-1;k;k>>=1){
            if(k&1)y=mul(x,y);
            x=mul(x,x);
        }
        return y;
    }
    vector<U> recip;
    U bias;
    void setup(int retry){
        bias=(1ULL<<(N-1))+(U(retry)<<24);
        recip.resize(count);
        U acc=1;
        for(unsigned i=0;i<count;i++){
            U x=bias+2*i;
            recip[i]=acc;
            acc=mul(acc,mul(x,x)^x);
        }
        acc=inv(acc);
        for(unsigned i=count;i-->0;){
            U x=bias+2*i;
            recip[i]=mul(acc,recip[i]);
            acc=mul(acc,mul(x,x)^x);
        }
        require(acc==1,"batch inversion failed");
    }
    bool run(Pair& t, uint32_t* tab){
        const Linear &A=frob[t.a],&B=frob[t.b];
        const U e=A.eval6(bias),f=B.eval6(bias);
        auto deriv=[&](unsigned i){
            U x=bias+2*i;
            U u=A.eval3(x)^e, v=B.eval3(x)^f;
            return mul(mul(x^u,x^v),recip[i])^1;
        };
        std::fill_n(tab,1<<S,uint32_t(0));
        constexpr unsigned block=64;
        alignas(64) uint32_t keys[block];
        for(unsigned base=0;base<count;base+=block){
            for(unsigned ix=0;ix<block;ix++){
                U d=deriv(base+ix);
                U a=coords.eval6(d),b=a&((a<<1)|(a>>(N-1)));
                D c=prod(a,reverse(b)>>(64-N));
                U corr=U(c&mask)^U(c>>N);
                uint32_t k=(corr*0x9e3779b97f4a7c15ULL)>>32;
                keys[ix]=k;
                __builtin_prefetch(tab+(k&((1<<S)-1)),1,1);
            }
            for(unsigned ix=0;ix<block;ix++){
                unsigned m=base+ix;
                uint32_t key=keys[ix];
                auto& slot=tab[key&((1<<S)-1)];
                auto old=slot;slot=(key&~mod)|m;
                if(old&&!((old^key)&~mod)){
                    U x=bias+2*m,d=deriv(m);
                    U y=bias+2*(old&mod),b=deriv(old&mod);
                    for(int r=0;r<N;r++){
                        if(b==d && (x^y)>1){
                            t.answer={N,P,x,y};return true;
                        }
                        b=mul(b,b);y=mul(y,y);
                    }
                }
            }
        }
        return false;
    }
};
template<int N,U P,int S> void scan(){
    double start=omp_get_wtime();
    auto good=standard(N);
    set<U> seen;
    vector<Pair> tasks;
    for(int b=2;b<N;b++)for(int a=1;a<b;a++){
        U d=rot((U(1)<<a)+(U(1)<<b)-1,N);
        if(!seen.insert(d).second || good.count(d))continue;
        tasks.push_back({a,b,d,small(d,N)});
    }
    Search<N,P,S> field;
    for(int retry=0;retry<8;retry++){
        size_t remaining=count_if(tasks.begin(),tasks.end(),[](auto& p){return !p.answer.m;});
        if(!remaining)break;
        fprintf(stderr,"%d retry=%d remaining=%zu\n",N,retry,remaining);
        field.setup(retry);
        #pragma omp parallel
        {
            vector<uint32_t> tab(1<<S);
            #pragma omp for schedule(dynamic)
            for(size_t i=0;i<tasks.size();i++){
                auto& t=tasks[i];
                if(!t.answer.m)field.run(t,tab.data());
            }
        }
    }
    for(auto& t:tasks){
        auto a=t.answer;
        require(a.m,"missing witness");
        printf("%d,%d,%lu,%lu,%lu,%lu\n",N,a.m,a.p,t.d,a.x,a.y);
    }
    fflush(stdout);
    fprintf(stderr,"%d total=%zu exclusions=%zu known=%zu %.2fs\n",N,seen.size(),tasks.size(),seen.size()-tasks.size(),omp_get_wtime()-start);
}
int main(){
    scan<35,5,17>();
    scan<37,63,18>();
    scan<39,17,19>();
    scan<41,9,19>();
    scan<43,89,20>();
    scan<45,27,20>();
    scan<47,33,21>();
}
