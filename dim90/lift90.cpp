// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include "field45.hpp"
#include <ctime>
#include <omp.h>
constexpr U period=1867833;
static_assert(N%period==0 && N==U(1867833)*18837001);
struct Row {U typ,k,e,r,expected;};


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
        for(U f:{3,11,19,331,18837001})if(!C(c,N/f))exact=false;
        if(exact)return c;
    }
    abort();
}
struct Matrix {
    U a,b,c,d;
    Matrix operator*(Matrix y) const {
        return {
            fold(cl(a,y.a)^cl(b,y.c)),fold(cl(a,y.b)^cl(b,y.d)),
            fold(cl(c,y.a)^cl(d,y.c)),fold(cl(c,y.b)^cl(d,y.d))
        };
    }
};
struct Frobenius {
    U table[6][256]{};
    explicit Frobenius(int k){
        for(int i=0;i<6;i++)for(int j=1;j<256;j++){
            int bit=8*i+countr_zero(I(j));
            if(bit>=n)continue;
            U y=power(U(1)<<bit,U(1)<<(k%n));
            table[i][j]=table[i][j&(j-1)]^y;
        }
    }
    U operator()(U x)const{
        return table[0][x&255]^table[1][(x>>8)&255]^table[2][(x>>16)&255]^
               table[3][(x>>24)&255]^table[4][(x>>32)&255]^table[5][x>>40];
    }
    Matrix operator()(Matrix x)const{
        return {(*this)(x.a),(*this)(x.b),(*this)(x.c),(*this)(x.d)};
    }
};
struct Kasami {
    Frobenius s1,s2,s3,s6,s12;
    Kasami(int k):s1(k),s2(2*k),s3(3*k),s6(6*k),s12(12*k){}
    Matrix product(U a) const {
        U y=s1(a),z=s2(a),d=mul(a,y),c=d^y;
        Matrix A3={mul(z,c^a),mul(z,d^a),c,d};
        auto A6=s3(A3)*A3;
        auto A12=s6(A6)*A6;
        auto A24=s12(A12)*A12;
        auto A36=s12(A24)*A12;
        auto A42=s6(A36)*A6;
        return s3(A42)*A3;
    }
    bool hit(U b)const{
        if(b==1)return true;
        auto P=product(b^1);
        return P.a==P.d&&(P.a!=1||P.b||P.c);
    }
};
U trace_mask(){
    U mask=0;
    for(int j=0;j<n;j++){
        U x=U(1)<<j,r=0;
        for(int k=0;k<n;k++){
            r^=x;
            x=mul(x,x);
        }
        check(r<2);
        mask|=r<<j;
    }
    return mask;
}
struct Dob {
    Frobenius frob{9};
    U trace_mask;
    bool dobbertin(U v)const{
        if(v==1)return true;
        U x=v,y=0,z=0,r=0,h=0;
        for(I i=1;i<=4;i++){
            v=frob(v);
            if(i==4)h=mul(v,r);
            if(i>=3)r^=mul(v,z);
            if(i>=2)z^=mul(v,y);
            y^=mul(v,x);
            x^=v;
        }
        U a=mul(x,h),b=mul(x,z);
        U c=1^y^b^mul(mul(x,x),r^a);
        U l=1^y^b^mul(z,z);
        U num=r^a^mul(a,a)^mul(l,c);
        U den=1^mul(mul(x,x),c);
        check(den!=0);
        U g=mul(num,power(den,(U(1)<<(9))-2));
        g&=trace_mask;
        return __builtin_parityll(g)==0;
    }
};
struct State {U t,prev,curr,coeff;};
constexpr U P=18837001;
template<int kind> U solve(Row row,U c,U bound){
    auto [typ,k,e,r,expected]=row;
    check(0<r&&r<=period/2&&k>0&&k<=22&&(kind==3||gcd(k,U(n))==1));
    check(typ==kind);
    constexpr bool gold=kind==1;
    U b=U(1)<<k;
    check(e==(kind==3?M/511-2:gold?b+1:1+b*b-b));
    Kasami K(k);
    U trace=trace_mask();
    Dob D; D.trace_mask=trace;
    auto hit=[&](U y){return kind==3?D.dobbertin(y):gold?bool(popcount(y&trace)&1):K.hit(y);};
    check(!hit(0)&&hit(1));
    for(U a=1;a<=128;a++){
        U v=a;
        check(hit(power(a,e)^power(a^1,e)));
        if(kind!=2)continue;
        Matrix T{1,0,0,1};
        for(int j=0;j<n;j++){
            T=Matrix{v,v,1,0}*T;
            v=power(v,b);
        }
        auto t=K.product(a);
        check(t.a==T.a&&t.b==T.b&&t.c==T.c&&t.d==T.d);
        check(mul(t.a,t.d)==(1^mul(t.b,t.c)));
        check((t.a^t.d)<2);

    }
    constexpr U cap=1024;
    State states[cap];
    U max_hit=0,used=0,survivors=0;
    U step=C(c,period);
    U inv[256]{};
    for(U j=1;j<=255;j+=2)inv[j]=power(C(c,j),M-e);
    for(U h:{r}){
        U prev=C(c,period-h),curr=C(c,h);
        for(U i=0;i<bound;i+=cap){
            U count=0;
            for(U z=i;z<min(bound,i+cap);z++){
                U t=h+z*period;
                if(t%P){
                    states[count++]={t,curr,curr,mul(curr,curr)};
                    used++;
                }
                U next=mul(step,curr)^prev;
                prev=curr;curr=next;
            }
            for(U j=1;j<=255&&count;j+=2){
                U out=0;
                for(U z=0;z<count;z++){
                    auto x=states[z];
                    U y=mul(inv[j],x.curr);
                    if(hit(y))continue;
                    U next=mul(x.coeff,x.curr)^x.prev;
                    states[out++]={x.t,x.curr,next,x.coeff};
                }
                if(out<count)max_hit=max(max_hit,j);
                count=out;
            }
            for(U z=0;z<count;z++){
                check(states[z].t==expected);
                survivors++;
            }
        }
    }
    if(bound==P)check(used==P-1&&survivors==1);
    printf("e=%lu tested=%lu max_hit=%lu survivors=%lu expected=%lu\n",e,used,max_hit,survivors,expected);
    fflush(stdout);
    return used;
}
int main(int argc,char **argv){
    double start=omp_get_wtime();
    field_test();
    U c=generator_trace();
    vector<Row> rows;
    Row r;
    while(scanf("%lu%lu%lu%lu%lu",&r.typ,&r.k,&r.e,&r.r,&r.expected)==5)rows.push_back(r);
    check(feof(stdin)&&rows.size()==24);
    printf("q=%lu c=%lu period=%lu P=%lu\n",q,c,period,P);
    U bound=argc==1?P:strtoul(argv[1],nullptr,10);
    check(bound>0&&bound<=P);
    U total=0;
    #pragma omp parallel for schedule(dynamic) reduction(+:total)
    for(auto row:rows){
        if(argc>2&&row.e!=strtoul(argv[2],nullptr,10))continue;
        total+=row.typ==1?solve<1>(row,c,bound):row.typ==2?solve<2>(row,c,bound):solve<3>(row,c,bound);
        fprintf(stderr,"e=%lu done %.3fs cpu=%.3fs\n",row.e,omp_get_wtime()-start,clock()/double(CLOCKS_PER_SEC));
    }
    printf("total=%lu\n",total);
}
