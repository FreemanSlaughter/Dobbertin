#include "field.hpp"
#include <omp.h>

struct Bits{
    vector<U> b;
    Bits(Z n):b((n+63)/64){}
    void set(Z i){b[i/64]|=U(1)<<(i%64);}
    bool has(Z i)const{return (b[i/64]>>(i%64))&1;}
};
int main(int argc,char**argv){
    require(argc==2,"usage: lifts m");
    int m=atoi(argv[1]);
    double start=omp_get_wtime();
    const Field F(m);
    const Z q=F.q,M=F.M,N=F.N;
    const Z a=F.primitive(), c=F.generator_trace();
    Powers P(F,a);
    vector<Z> L(q), C(q/2+1);
    Z x=1;
    for(Z j=0;j<M;j++){L[x]=j;x=F.mul(x,a);}
    C[1]=c;
    for(Z j=2;j<=q/2;j++)C[j]=F.mul(c,C[j-1])^C[j-2];
    auto trace=[&](U j){Z k=j%N;return C[min(k,N-k)];};
    auto good=standard(2*m), sub=standard(m);
    vector<I> exps(sub.begin(),sub.end());
    printf("m=%d q=%u tail=%u alpha=%u c=%u base=%zu known=%zu\n",m,q,F.p,a,c,sub.size(),good.size());fflush(stdout);
    #pragma omp parallel for schedule(dynamic) ordered
    for(size_t index=0;index<exps.size();index++){
        const Z e=exps[index];
        vector<Z> R;
        // In dimension 54 also restrict to degree 18. Its multiplicative
        // group has order 511*513, with 511|M and 513|N.
        if(m==27){
            set<Z> residues;
            for(I v:standard(18))for(int k=0;k<18;k++){
                Z w=(v<<k)%((1<<18)-1);
                if(w%511==e%511)residues.insert(w%513);
            }
            for(Z b:residues)for(Z t=b;t<=q/2;t+=513)R.push_back(t);
        } else {
            // Restriction to F4 forces 3|d, hence 3|t when m is odd.
            Z step=(m&1)?3:1;
            R.reserve(1+q/(2*step));
            for(Z t=0;t<=q/2;t+=step)R.push_back(t);
        }
        if(!R.empty()){
        Bits image(q);
        image.set(1);
        for(Z y=2;y<q;y+=2){
            Z d=P.scaled(L[y],e)^P.scaled(L[y+1],e);
            image.set(d);
        }
        for(Z j=1;j<=min<Z>(q/2,256);j+=2){
            Z inv=F.power(C[j],M-e);
            size_t u=0;
            for(Z t:R){
                Z d=F.mul(inv,trace(U(j)*t));
                if(!image.has(d))R[u++]=t;
            }
            R.resize(u);
        }
        }
        #pragma omp ordered
        {
            printf("e=%u left=%zu",e,R.size());
            if(R.size()>1000)printf(" large survivor set"); else
            for(Z t:R){
                I z=I(e)-t;if(z&1)z+=N;
                I r=mod(z/2,N),d=rot(e+r*M,2*m);
                printf(" %ld%s",d,good.count(d)?"":"?");
            }
            printf("\n");fflush(stdout);
        }
    }
    fprintf(stderr,"m=%d elapsed %.2fs\n",m,omp_get_wtime()-start);
}
