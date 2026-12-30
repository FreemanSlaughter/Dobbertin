// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include "field35.hpp"
#include <omp.h>
constexpr U period=1419;
static_assert(N%period==0 && N==U(1419)*281*86171);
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
        for(U f:{3,11,43,281,86171})if(!C(c,N/f))exact=false;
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
struct Pass {U j=0; vector<U> surviving;};
Pass filter(const Row& row,const Image& image,U c,const vector<U>& tests){
    vector<State> v;
    v.reserve(tests.size());
    for(U t:tests){
        U curr=C(c,t);
        v.push_back({t,curr,curr,mul(curr,curr)});
    }
    U d=mul(c,c),curr=c,prev=c;
    Pass ans;
    for(U j=1;j<65536&&v.size()>U(row.expected!=0);j+=2){
        U inv=power(curr,M-row.e),count=0;
        for(auto x:v){
            U y=mul(inv,x.curr);
            if(row.typ==1?(popcount(normal(y))&1):image.hit(y))continue;
            U next=mul(x.coeff,x.curr)^x.prev;
            v[count++]={x.t,x.curr,next,x.coeff};
        }
        v.resize(count);
        ans.j=j;
        U next=mul(d,curr)^prev;
        prev=curr;curr=next;
    }
    for(auto x:v)ans.surviving.push_back(x.t);
    return ans;
}
constexpr U H=N/281;
void solve(Row row,U c){
    auto [typ,k,e,r,s,expected]=row;
    check(0<r&&r<s&&s<=period/2);
    if(typ==1)check(1<=k&&k<=17&&gcd(U(n),k)==1&&e==1+(U(1)<<k));
    Image image;
    if(typ!=1)image.prepare(e);
    vector<U> tests;
    for(U h:{r,s})for(U t=h;t<H;t+=period)if(gcd(t,H)==3)tests.push_back(t);
    check(tests.size()==172340);
    auto a=filter(row,image,C(c,281),tests);
    if(a.surviving.size()>100)abort();
    vector<U> lifts;
    for(U h:a.surviving)for(U t=h;t<N;t+=H)if(gcd(t,N)==3)lifts.push_back(t);
    check(lifts.size()==280*a.surviving.size());
    auto b=filter(row,image,c,lifts);
    printf("e=%lu small_j=%lu small_left=%zu full_tests=%zu full_j=%lu left=%zu",e,a.j,a.surviving.size(),lifts.size(),b.j,b.surviving.size());
    for(U t:b.surviving)printf(" %lu",t);
    printf("\n");fflush(stdout);
    check(b.surviving.size()==U(expected!=0));
    if(expected)check(b.surviving[0]==expected);
}
int main(){
    double start=omp_get_wtime();
    field_test();
    U c=generator_trace();
    vector<Row> rows;
    Row r;
    while(scanf("%lu%lu%lu%lu%lu%lu",&r.typ,&r.k,&r.e,&r.r,&r.s,&r.expected)==6)rows.push_back(r);
    check(feof(stdin)&&rows.size()==25);
    printf("q=%lu c=%lu period=%lu H=%lu\n",q,c,period,H);
    for(auto row:rows){
        solve(row,c);
        fprintf(stderr,"e=%lu done %.3fs\n",row.e,omp_get_wtime()-start);
    }
}
