// g++ -std=c++20 -O3 -march=native -fopenmp fast.cpp -o fast
// OMP_NUM_THREADS=3 ./fast >ranks23.csv
// Optional arguments FIRST LAST restrict the output to zero-based indices
// in [FIRST,LAST). Columns d and inverse are least binary rotations.
#include "field.hpp"
#include <omp.h>
constexpr Z n=23, q=1<<n, M=q-1, num=(q-2)/n+1;
constexpr int pairs=(q/2-1)/n;
alignas(4096) static Z id[1<<21];
alignas(4096) static Z low[1<<11],high[1<<12], normal[3][256];
alignas(4096) static pair<Z,Z> inputs[pairs];
struct Rep{Z d,e,value;};
vector<Rep> reps;
inline Z reduce(U w) {
    U h=w>>23;
    w=(w&M)^h^(h<<5);
    h=w>>23;
    return (w&M)^h^(h<<5);
}
// Unreduced polynomial product for alpha^(v mod M).
inline U raw(U v) {
    Z j=(v&M)+(v>>23);
    if(j>=M)j-=M;
    return clprod(low[j&2047],high[j>>11]);
}
inline Z coord(Z w) {
    return normal[0][w&255]^normal[1][(w>>8)&255]^normal[2][w>>16];
}
// coord(x) is cyclic under squaring. Every x outside F_2 has a rotation
// ending in 01, whose remaining 21 bits index a table of orbit numbers.
inline Z at(Z x) {
    U v=coord(x);v|=v<<n;
    Z b=(v&~(v>>1))&M;
    return ((v>>countr_zero(b))&M)>>2;
}
void prepare(){
    Field F(n);
    require(F.p==33,"field tail");
    Z alpha=F.primitive();
    Z a=1; for(auto&x:low){x=a;a=F.mul(a,alpha);}
    Z b=1;for(auto&x:high){x=b;b=F.mul(b,a);}
    for(Z i=0;i<3;i++)for(Z j=0;j<256;j++){
        Z x=(j<<(8*i))&M,z=0;
        for(Z k=0;k<n;k++){z|=(popcount(x&0x4e7751u)&1)<<k;x=F.mul(x,x);}
        normal[i][j]=z;
    }
    Z basis[n]={},rank=0;
    for(Z i=0;i<n;i++){
        Z x=coord(1u<<i);
        while(x){
            Z& y=basis[countr_zero(x)];
            if(y)x^=y;else {y=x;rank++;break;}
        }
    }
    require(rank==n,"coordinate rank");
    // Store the two logs for one input pair per nontrivial Frobenius orbit.
    vector<Z> log(q);
    Z x=1;
    for(Z i=0;i<M;i++){log[x]=i;x=F.mul(x,alpha);}
    require(x==1,"power order");
    Z count=0;
    vector<bool> used(q);
    for(Z x=2;x<q;x+=2)if(!used[x]){
        inputs[count++]={log[x],log[x^1]};
        Z y=x;
        for(Z i=0;i<n;i++){
            used[y]=used[y^1]=true;
            y=F.mul(y,y);
        }
    }
    require(count==pairs,"pair count");
    fill(used.begin(),used.end(),false);
    Z code=1; // Output orbit zero is reserved for the field element 1.
    vector<Z> target(q);
    for(Z x=2;x<q;x++)if(!used[x]){
        Z y=x;
        for(Z i=0;i<n;i++){
            target[y]=id[at(y)]=code;
            used[y]=true;
            y=F.mul(y,y);
        }
        code++;
    }
    require(code==num,"orbit count");
    for(Z x=2;x<q;x++)require(id[at(x)]==target[x],"index collision");
    for(Z d=1;d<M;d+=2){
        bool reject=false;
        for(Z i=1;i<n;i++)if(((d>>i)|((d<<(n-i))&M))<d){reject=true;break;}
        if(reject||gcd(d,M)!=1)continue;
        Z e=rot(inverse(d,M),n);
        if(d<=e)reps.push_back({d,e,0});
    }
    fprintf(stderr,"n=23 pair count=%u reps=%zu alpha=%u\n",count,reps.size(),alpha);
}
__attribute__((noinline)) Z scan(U d){
    alignas(64) U bits[(num+63)/64]={};
    bits[0]=1; // Input pair {0,1}. Every other input orbit has odd size 23.
    for(auto [a,b]:inputs){
        // The two nonzero distinct powers sum to a nonzero field element.
        Z x=reduce(raw(a*d)^raw(b*d));
        Z w=x==1?0:id[at(x)];
        bits[w>>6]^=U(1)<<(w&63);
    }
    Z count=0;
    for(auto x:bits)count+=popcount(x);
    return n*count-(n-1)*(bits[0]&1);
}
int main(int argc,char**argv) {
    double tic=omp_get_wtime();
    prepare();
    auto known=standard(n);
    int first=argc>1?atoi(argv[1]):0,last=argc>2?atoi(argv[2]):int(reps.size());
    last=min(last,int(reps.size()));
    int step=2000;
    puts("n,d,inverse,rank");
    fprintf(stderr,"prepared in %.2fs\n",omp_get_wtime()-tic);
    tic=omp_get_wtime();
    for(int start=first;start<last;start+=step){
        int end=min(start+step,last);
        #pragma omp parallel for schedule(static)
        for(int i=start;i<end;i++) reps[i].value=scan(reps[i].d);
        for(int i=start;i<end;i++){
            auto [d,e,v]=reps[i];
            require(v<=q/2 && (v&1)==0 && bool(known.count(d))==(v==q/2),"rank mismatch");
            printf("%u,%u,%u,%u\n",n,d,e,v);
        }
        fflush(stdout);
        fprintf(stderr,"%d-%d %.2fs\n",first,end,omp_get_wtime()-tic);
    }
}
