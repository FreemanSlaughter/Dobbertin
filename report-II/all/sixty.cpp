// Sparse variant when additional subfield restrictions leave very few t.
#include "field.hpp"
#include <omp.h>
struct State { Z t, prev, value, coeff; };
int main(){
    const int m=30;
    const Field F(m);
    const Z q=F.q,M=F.M,N=F.N,a=F.primitive(),c=F.generator_trace();
    const Z samples=1u<<23, probes=4096;
    const auto sub=standard(m), good=standard(2*m);
    printf("m=%d q=%u tail=%u alpha=%u c=%u base=%zu known=%zu\n",m,q,F.p,a,c,sub.size(),good.size());
    double start=omp_get_wtime();
    vector<Z> C(probes+1);C[1]=c;
    for(Z j=2;j<=probes;j++)C[j]=F.mul(c,C[j-1])^C[j-2];
    for(I e:sub){
        vector<Z> residues{0};
        Z period=1;
        for(int s:{10,6}){
            const Z M0=(1u<<s)-1,N0=M0+2;
            set<Z> allowed;
            for(I d:standard(2*s))for(int k=0;k<2*s;k++)
                if((d<<k)%M0==e%M0)allowed.insert((d<<k)%N0);
            const Z next=lcm(period,N0);
            vector<Z> out;
            for(Z r:residues)for(Z x=r;x<next;x+=period)
                if(allowed.count(x%N0))out.push_back(x);
            residues.swap(out);period=next;
        }
        vector<State> R;
        for(Z r:residues)for(Z t=r;t<=q/2;t+=period){
            Z b=F.C(c,t);
            R.push_back({t,0,b,b});
        }
        fprintf(stderr,"e=%ld initial=%zu\n",e,R.size());
        vector<U> image(q/64);
        for(Z x=0;x<2*samples;x+=2){
            Z d=F.power(x,e)^F.power(x+1,e);
            image[d/64]|=U(1)<<(d%64);
        }
        for(Z j=1;j<=probes;j++){
            Z inv=F.power(C[j],M-e);
            size_t u=0;
            for(auto r:R){
                Z d=F.mul(inv,r.value);
                if(!((image[d/64]>>(d%64))&1)){
                    Z next=F.mul(r.value,r.coeff)^r.prev;
                    R[u++]={r.t,r.value,next,r.coeff};
                }
            }
            R.resize(u);
        }
        printf("e=%ld left=%zu",e,R.size());
        for(auto r:R){
            I z=e-r.t;if(z&1)z+=N;
            I d=rot(e+mod(z/2,N)*M,2*m);
            printf(" %ld%s",d,good.count(d)?"":"?");
        }
        printf("\n");fflush(stdout);
        fprintf(stderr,"time %.2fs\n",omp_get_wtime()-start);
    }
}
