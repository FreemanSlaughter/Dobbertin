// GCC 12+, c++20. Unconditional rank counting from derivative orbit parities.
// Runs on a single core.  The entries power and id are two full field tables.
#include "field.hpp"
#include <chrono>
using namespace std;
template<int n>
void spectrum(){
    Field F(n);
    constexpr Z q=1<<n,M=q-1;
    Z gen=F.primitive();
    vector<Z> power(q),id(q,~0u);
    vector<pair<Z,Z>> inputs;
    {
        vector<Z> logs(q);
        Z a=1;
        for(Z j=0;j<M;j++){
            logs[a]=j;
            power[j]=a;
            a=F.mul(a,gen);
        }
        vector<bool> used(q);
        for(Z x=2;x<q;x+=2)if(!used[x]){
            inputs.emplace_back(logs[x],logs[x+1]);
            Z y=x;
            for(int j=0;j<n;j++){used[y]=used[y^1]=true;y=F.mul(y,y);}
        }
        require(inputs.size()*n==q/2-1,"orbit count");
    }
    Z num=0;
    for(Z x=1;x<q;x++)if(id[x]==~0u){
        Z y=x;
        for(int j=0;j<n;j++){id[y]=num;y=F.mul(y,y);}
        num++;
    }
    require(num==1+(q-2)/n,"orbit ids");
    vector<U> bits((num+63)/64);
    auto good=standard(n);
    auto scaled=[&](U j){
        Z a=(j&M)+(j>>n);
        return power[a>=M?a-M:a];
    };
    int reps=0;
    auto start=chrono::steady_clock::now();
    fprintf(stderr,"n=%d generator=%u tail=%u\n",n,gen,F.p);
    for(Z d=1;d<M;d+=2){
        bool reject=false;
        for(int i=1;i<n;i++)if(((d>>i)|((d<<(n-i))&M))<d){reject=true;break;}
        if(reject || gcd(d,M)>1)continue;
        Z e=rot(inverse(d,M),n);
        if(e<d)continue;
        fill(bits.begin(),bits.end(),0);
        bits[0]=1;
        for(auto [u,v]:inputs){
            Z w=id[scaled(U(d)*u)^scaled(U(d)*v)];
            bits[w>>6]^=U(1)<<(w&63);
        }
        Z count=0;
        for(U x:bits)count+=popcount(x);
        Z rank=n*count-(n-1)*(bits[0]&1);
        require(rank<=q/2 && (rank&1)==0 && good.count(d)==(rank==q/2),"unexpected rank");
        printf("%d,%u,%u,%u\n",n,d,e,rank);
        if(++reps%2000==0){
            fprintf(stderr,"%u %d %.2fs\n",n,reps,chrono::duration<double>(chrono::steady_clock::now()-start).count());fflush(stdout);
        }
    }
    fprintf(stderr,"n=%d complete, %u\n",n,reps);fflush(stdout);
}
int main(){
    puts("n,d,inverse,rank");
    spectrum<7>();spectrum<11>();spectrum<13>();spectrum<17>();spectrum<19>();
}
