// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include "field37.hpp"
#include <ctime>
constexpr U H=5331, F=25781083, R=223;
static_assert(H*F==N && U(223)*616318177==M);
U C(U c,U j){
    U a=0,b=c;
    for(int i=int(bit_width(j))-1;i>=0;i--){
        U d=mul(a,b)^c;
        if((j>>i)&1){a=d;b=mul(b,b);}
        else {b=d;a=mul(a,a);}
    }
    return a;
}
U generator_trace(){
    for(U c=1;c<q;c++){
        if(C(c,N))continue;
        bool exact=true;
        for(U f:{3,1777,25781083})if(!C(c,N/f))exact=false;
        if(exact)return C(c,F);
    }
    abort();
}
U inverse(U a){
    U x=1;
    for(U e=U(222)*616318176-1,b=a;e;e>>=1,b=V(b)*b%M)
        if(e&1)x=V(x)*b%M;
    check(V(x)*a%M==1);
    return x;
}
U derive(U e,U x){return power(x,e)^power(x^1,e);}
Normal normal;
struct Target {U key; I index,j,next;};
struct Witness {U e=0,t=0,j=0,x=0;};
struct Search {
    U trace[H];
    I phase[R]{};
    vector<Target> T;
    vector<I> head=vector<I>(1<<19);
    vector<Witness> W;
    I left=0;
    U e=0,dual=0;
    static I hash(U v){return (v*0x9e3779b97f4a7c15ULL)>>(64-19);}
    U canonical(U y)const{
        U v=normal(y);
        I p=phase[v%R];
        if(v%R==0){
            U z=v;
            for(int i=1;i<n;i++){
                z=(z>>1)|((z&1)<<(n-1));
                v=min(v,z);
            }
            return v;
        }
        return ((v<<p)&M)|(v>>(n-p));
    }
    void add(U y,I index,I j){
        U key=canonical(y);
        auto &h=head[hash(key)];
        T.push_back({key,index,j,h});
        h=T.size()-1;
    }
    Search(U c,U d):e(d),dual(inverse(d)){
        for(I r=1;r<R;r++){
            I v=r;
            for(int p=1;p<n;p++)if((U(r)<<p)%R<v){phase[r]=p;v=(U(r)<<p)%R;}
        }
        T.push_back({});
        trace[0]=0;trace[1]=c;
        for(U j=2;j<H;j++)trace[j]=mul(trace[j-1],c)^trace[j-2];
        vector<I> reps;
        for(I j=1;j<H;j++)if(j%1777){
            bool ok=true;
            for(int p=0;p<n;p++){
                U w=(U(j)<<p)%H;
                if(w<j||H-w<j){ok=false;break;}
            }
            if(ok)reps.push_back(j);
        }
        check(reps.size()==72);
        for(U a:{e,dual})for(U t=3;t<H/2;t+=3){
            I idx=W.size();
            W.push_back({a,t});
            for(I j:reps){
                U b=mul(trace[j*t%H],power(trace[j],M-a));
                add(e==a?b:power(b,M-e),idx,j);
            }
        }
        left=W.size();
        check(left==1776);
    }
    void test(U x,U y){
        U key=canonical(y);
        for(I i=head[hash(key)];i;i=T[i].next){
            auto item=T[i];
            auto& w=W[item.index];
            if(w.j||item.key!=key)continue;
            check(derive(e,x)==y);
            U u=w.e==e?x:mul(power(x,e),power(y,M-1));
            U b=derive(w.e,u);
            for(U j=item.j,p=0;p<n;p++,j=j*2%H){
                if(b==mul(trace[j*w.t%H],power(trace[j],M-w.e))){
                    w.j=j;w.x=u;left--;break;
                }
            }
            check(w.j!=0);
        }
    }
};
struct FrobeniusSum {
    U tab[4][256]{};
    FrobeniusSum(int i){
        for(int k=0;k<4;k++)for(I v=1;v<256;v++){
            U x=U(1)<<(8*k+countr_zero(v));
            tab[k][v]=tab[k][v&(v-1)]^power(x,U(1)<<i)^x;
        }
    }
    U operator()(I x)const{
        return tab[0][x&255]^tab[1][(x>>8)&255]^tab[2][(x>>16)&255]^tab[3][x>>24];
    }
};
template<bool niho> I run(U c,U limit){
    constexpr U e=niho?262655:262147;
    Search S(c,e);
    FrobeniusSum s(18),t(9),w(1);
    constexpr I batch=256;
    U prefix[batch+1],den[batch];
    for(U i=2;i<limit&&S.left;i+=2*batch){
        if(niho){
            U a=prefix[0]=1;
            for(I k=0;k<batch;k++){
                den[k]=w(i+2*k);
                a=prefix[k+1]=mul(a,den[k]);
            }
            U z=power(a,M-1);
            for(I k=batch;k-->0;){
                U v=mul(z,prefix[k]);
                z=mul(z,den[k]);
                I x=i+2*k;
                S.test(x,1^mul(v,mul(s(x),t(x))));
            }
        }else{
            for(I k=0;k<batch;k++){
                I x=i+2*k;
                S.test(x,1^mul(s(x),w(x)^1));
            }
        }
        if((i&((U(1)<<27)-1))==2)
            fprintf(stderr,"e=%lu x=%lu remaining=%u cpu=%.2fs\n",e,i,S.left,clock()/double(CLOCKS_PER_SEC));
    }
    for(auto w:S.W)if(w.j)printf("%lu,%lu,%lu,%lu\n",w.e,w.t,w.j,w.x);
    fflush(stdout);
    fprintf(stderr,"e=%lu final remaining=%u cpu=%.2fs\n",e,S.left,clock()/double(CLOCKS_PER_SEC));
    return S.left;
}
int main(int argc,char **argv){
    field_test();
    U c=generator_trace();
    fprintf(stderr,"subgroup trace=%lu\n",c);
    U limit=argc>1?strtoul(argv[1],nullptr,10):U(1)<<31;
    check(2<limit&&limit<=(U(1)<<31));
    I left=run<false>(c,limit);
    left+=run<true>(c,limit);
    return left!=0;
}
