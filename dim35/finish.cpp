// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Direct search for all remaining derivative witnesses.
#define main sieve_main
#include "sieve.cpp"
#undef main
#include <immintrin.h>
#include <set>
#include <cinttypes>
inline U times_field(U x,U y){
    V z=(V)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),_mm_cvtsi64_si128(y),0);
    U a=z>>N,b=(U(z)&M)^a^(a<<2);
    return (b&M)^((b>>N)*5);
}
inline U times_index(U a,U b){
    V t=V(a)*b;
    U c=(U(t)&M)+U(t>>N);
    return c>=M?c-M:c;
}
U lowtab[1<<17],hightab[1<<18];
U exp_field(U e){return times_field(lowtab[e&131071],hightab[e>>17]);}
constexpr I samples=400000;
U input[samples], blocktab[5][256];
I shiftby[R];
U normal(U z){
    U v=0;
    for(int i=0;i<5;i++)v^=blocktab[i][(z>>(i*8))&255];
    return v;
}
void tables(){
    lowtab[0]=hightab[0]=1;
    for(I i=1;i<(1<<17);i++)lowtab[i]=times_field(lowtab[i-1],2);
    U s=power(2,1<<17);
    for(I i=1;i<(1<<18);i++)hightab[i]=times_field(hightab[i-1],s);
    U lin[40]{};
    for(U f=1;;f++){
        U pivot[N]{};
        int rank=0;
        for(I i=0;i<N;i++){
            U x=U(1)<<i,v=0;
            for(I j=0;j<N;j++){
                v|=U(popcount(x&f)&1)<<j;
                x=times_field(x,x);
            }
            lin[i]=v;
            while(v){
                auto p=countr_zero(v);
                if(pivot[p])v^=pivot[p];
                else{pivot[p]=v;rank++;break;}
            }
        }
        if(rank==N)break;
    }
    for(I i=0;i<5;i++)for(I j=1;j<256;j++)
        blocktab[i][j]=blocktab[i][j&(j-1)]^lin[i*8+countr_zero(j)];
    for(I i=0;i<R;i++){
        I b=i,c=i;
        for(I j=1;j<N;j++){
            c=2*c%R;
            if(c<b){b=c;shiftby[i]=j;}
        }
    }
    const Factor factors[]={31,71,127,P};
    #pragma omp parallel for
    for(I j=0;j<samples;j++){
        U x=exp_field(2*j+1)^1,z=0;
        for(auto &f:factors)z+=f.coord(x);
        input[j]=z%M;
        check(exp_field(input[j])==x);
    }
}
U rotated(U d){
    U a=d;
    for(I i=1;i<N;i++){d=2*d%M;a=min(a,d);}
    return a;
}
set<U> standard;
void insert_standard(U d){
    U e=1;
    for(U a=d,j=U(30)*70*126*(P-1)-1;j;j>>=1,a=times_index(a,a))
        if(j&1)e=times_index(e,a);
    check(times_index(e,d)==1);
    standard.insert(rotated(e));
    standard.insert(rotated(d));
}
void families(){
    for(I j=1;j<N;j++)if(gcd(j,N)==1){
        U b=U(1)<<j;
        insert_standard(b+1);
        insert_standard((times_index(b,b)+1+M-b)%M);
    }
    insert_standard((1<<17)+3);
    insert_standard((1<<17)+(1<<26)-1);
    insert_standard(M-1);
    insert_standard(M/127-2);
    check(standard.size()==53);
}
struct Witness{U x=0,y=0;};
U deriv(U x,U d){return power(x,d)^power(x^1,d);}
struct Finder {
    vector<U> slots=vector<U>(1<<18);
    U tag=0;
    Witness run(U d){
        if(++tag==1024){fill(slots.begin(),slots.end(),0);tag=1;}
        U base=exp_field(d),step=times_field(base,base);
        for(I j=0;j<samples;j++,base=times_field(base,step)){
            U v=normal(base^exp_field(times_index(input[j],d)));
            I p=shiftby[v%R];
            U key=((v<<p)&M)|(v>>(N-p));
            U &t=slots[(key*0x9e3779b97f4a7c15ULL)>>(64-18)];
            U k=(tag<<35)|key;
            if((t>>19)==k){
                U x=exp_field(2*j+1),y=exp_field(2*(t&524287)+1);
                U dx=deriv(x,d),dy=deriv(y,d);
                for(I z=0;z<N;z++){
                    if(dx==dy&&(x^y)>1)return {x,y};
                    y=mul(y,y);dy=mul(dy,dy);
                }
            }
            t=(k<<19)|j;
        }
        return {};
    }
};
int main(){
    vector<U> ds;
    U d;
    while(scanf("%" SCNu64,&d)==1)ds.push_back(d);
    check(feof(stdin));
    families();
    tables();
    vector<Witness> ws(ds.size());
    #pragma omp parallel
    {
        Finder f;
        #pragma omp for schedule(dynamic,16)
        for(size_t j=0;j<ds.size();j++)
            if(!standard.contains(rotated(ds[j])))ws[j]=f.run(ds[j]);
    }
    I left=0,failed=0;
    for(size_t j=0;j<ds.size();j++){
        auto [x,y]=ws[j];
        if(x)printf("%" PRIu64 ",%" PRIu64 ",%" PRIu64 "\n",ds[j],x,y);
        else if(standard.contains(rotated(ds[j])))left++;
        else{fprintf(stderr,"unresolved %" PRIu64 "\n",ds[j]);failed++;}
    }
    fprintf(stderr,"%zu inputs, %u standard, %u failed\n",ds.size(),left,failed);
    return failed!=0;
}
