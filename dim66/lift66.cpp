// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include "field33.hpp"
#include <omp.h>
constexpr U period=6147;
static_assert(N%period==0 && N==U(9)*67*683*20857);
struct Row {U typ,k,e,r,s,expected;};
Normal normal;

// C_j=gamma^j+gamma^(-j), starting with c=C_1.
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
        for(U f:{3,67,683,20857})if(!C(c,N/f))exact=false;
        if(exact)return c;
    }
    abort();
}
// Record rotations with the low bits 00001 and discard those five bits.
struct Image {
    vector<U> A;
    static U positions(U x){
        U y=x|(x<<n);
        return x&~((y>>1)|(y>>2)|(y>>3)|(y>>4));
    }
    static U address(U x,int i){
        U r=(x>>i)|((x<<(n-i))&M);
        return r>>5;
    }
    void prepare(U e){
        A.resize(U(1)<<(n-5-6));
        for(U x=0;x<(U(1)<<24);x+=2){
            U y=normal(power(x,e)^power(x^1,e));
            for(U mask=positions(y);mask;mask&=mask-1){
                U w=address(y,countr_zero(mask));
                A[w>>6]|=U(1)<<(w&63);
            }
        }
    }
    bool hit(U y)const{
        y=normal(y);
        U m=positions(y);
        if(!m)return false;
        U w=address(y,countr_zero(m));
        return (A[w>>6]>>(w&63))&1;
    }
};
struct State {U t, prev, curr, coeff;};
struct Result {U total, reject_gcd, probes,t;};
Result solve(Row row,U c){
    auto [typ,k,e,r,s,expected]=row;
    check(1<=k&&k<=16&&gcd(U(n),k)==1);
    check(0<r&&r<s&&s<period/2+1);
    U b=U(1)<<k;
    check((typ==1&&e==1+b)||(typ==2&&e==1+b*b-b));
    Image image;
    if(typ==2)image.prepare(e);
    vector<State> v;
    v.reserve(2*(N/period));
    U step=C(c,period);
    for(U h:{r,s}){
        U prev=C(c,period-h),curr=C(c,h);
        for(U t=h;t<N;t+=period){
            if(gcd(t,N)==3)v.push_back({t,0,curr,curr});
            U next=mul(step,curr)^prev;
            prev=curr;curr=next;
        }
    }
    U total=2*(N/period), reject_gcd=total-v.size();
    U j=0,prev=0,curr=c;
    for(;j<4096&&v.size()>1;j++){
        U inv=power(curr,M-e),count=0;
        for(auto x:v){
            U y=mul(inv,x.curr);
            if(typ==1?(popcount(normal(y))&1):image.hit(y))continue;
            U next=mul(x.coeff,x.curr)^x.prev;
            v[count++]={x.t,x.curr,next,x.coeff};
        }
        v.resize(count);
        U next=mul(c,curr)^prev;
        prev=curr;curr=next;
    }
    if(v.size()!=1||v[0].t!=expected){
        fprintf(stderr,"unexpected result e=%lu size=%zu\n",e,v.size());
        for(auto x:v)fprintf(stderr,"  %lu\n",x.t);
        abort();
    }
    return {total,reject_gcd,j,v[0].t};
}
int main(){
    double start=omp_get_wtime();
    field_test();
    U c=generator_trace();
    vector<Row> rows;
    Row r;
    while(scanf("%lu%lu%lu%lu%lu%lu",&r.typ,&r.k,&r.e,&r.r,&r.s,&r.expected)==6)rows.push_back(r);
    check(feof(stdin)&&rows.size()==19);
    vector<Result> results(rows.size());
    #pragma omp parallel for schedule(dynamic)
    for(I i=0;i<rows.size();i++){
        results[i]=solve(rows[i],c);
        fprintf(stderr,"row %u done %.3fs\n",i,omp_get_wtime()-start);
    }
    U total=0,rejected=0;
    printf("q=%lu c=%lu period=%lu\n",q,c,period);
    for(I i=0;i<rows.size();i++){
        auto [l,g,p,t]=results[i];
        total+=l;rejected+=g;
        printf("e=%lu total=%lu gcd=%lu probes=%lu t=%lu\n",rows[i].e,l,g,p,t);
    }
    printf("total=%lu gcd=%lu derivative=%lu survivors=%zu\n",total,rejected,total-rejected-rows.size(),rows.size());
}
