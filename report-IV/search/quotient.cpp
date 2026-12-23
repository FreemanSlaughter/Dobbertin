// Independent exact ranks for nonunits at n=11,23. No SIMD, logarithms
// obtained by repeated multiplication by the polynomial-basis generator.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>
using namespace std;
using U=uint32_t;
using V=uint64_t;
void check(bool b){if(!b)throw runtime_error("consistency error");}
U minimum(U x,U m,U n,bool both=false){
    U y=x;
    for(U j=0;j<n;j++){
        y=min(y,x);
        if(both)y=min(y,m-x);
        x=(2*x)%m;
    }
    return y;
}
struct Row {U t,offset,block;};
struct Result {U d,rank;};
void calculate(U n,U p){
    const U q=1u<<n,m=q-1;
    vector<U> logs(q,m),exp(m);
    U x=1;
    for(U j=0;j<m;j++){
        check(x && logs[x]==m);
        logs[x]=j;exp[j]=x;
        x<<=1;if(x&q)x^=q+p;
    }
    check(x==1);
    vector<Result> out={{m,2}};
    for(U g=2;g<m;g++)if(m%g==0){
        const U k=m/g;
        vector<U> A(m),block(g),canon(k);
        for(U s=1;s<k;s++){
            for(U j=0;j<g;j++){
                U l=logs[1^exp[s+j*k]];
                A[g*s+j]=(m-l)%k;
            }
            canon[s]=minimum(s,k,n);
        }
        U size=k;
        for(U r=1;r<g;r++)if(minimum(r,g,n)==r){
            block[r]=size;size+=k;
        }
        vector<Row> rows;
        for(U t=1;t<=k/2;t++){
            U z=logs[1^exp[g*t]],r=z%g;
            if(r?block[r]>0:minimum(t,k,n,true)==t)
                rows.push_back({t,z/g,block[r]});
        }
        check(rows.size()*2*n==k-1);
        vector<U> inv(k,0);
        for(U h=1;h<k;h++)if(gcd(h,k)==1){
            // The two proper factors at each tested dimension are prime.
            U a=h,r=1;
            for(U e=k-2;e;e>>=1,a=V(a)*a%k)if(e&1)r=V(r)*a%k;
            check(V(h)*r%k==1);inv[h]=r;
        }
        for(U h=1;h<k;h++)if(inv[h] && minimum(h,k,n)==h){
            vector<V> bits((size+63)/64);
            bits[0]=1;
            for(auto row:rows){
                U s=V(inv[h])*row.t%k;
                U offset=V(inv[h])*row.offset%k;
                for(U j=0;j<g;j++){
                    U y=A[g*s+j]+offset;
                    if(y>=k)y-=k;
                    U id=row.block?row.block+y:canon[y];
                    bits[id/64]^=V(1)<<(id%64);
                }
            }
            U count=0;
            for(V w:bits)count+=popcount(w);
            U rank=count*n-(n-1)*(bits[0]&1)+((g/2)&1);
            check((rank&1)==0 && rank<=q/2);
            out.push_back({g*h,rank});
        }
    }
    sort(out.begin(),out.end(),[](Result a,Result b){return a.d<b.d;});
    for(auto r:out)cout<<n<<','<<r.d<<','<<r.rank<<'\n';
}
int main(){
    cout<<"n,d,rank\n";
    calculate(11,5);
    calculate(23,33);
}
