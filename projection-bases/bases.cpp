// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include <algorithm>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <set>
#include <vector>
using namespace std;
using U=uint64_t;
using I=uint32_t;
void check(bool ok){if(!ok)abort();}

template<int m,I tail>
struct Field {
    static constexpr I q=1u<<m, M=q-1, N=q+1;
    vector<I> L=vector<I>(q), E=vector<I>(M), C=vector<I>(N+1);
    I multiply(I a,I b)const{
        I z=0;
        for(;b;b>>=1){
            if(b&1)z^=a;
            a=(a<<1)^((a>>(m-1))*(q+tail));
        }
        return z;
    }
    I reduce(U n)const{
        I a=(n&M)+(n>>m);
        return a>=M?a-M:a;
    }
    I power(I x,I d)const{return x?E[reduce(U(L[x])*d)]:0;}
    I mul(I a,I b)const{return a&&b?E[(L[a]+L[b])%M]:0;}
    Field(){
        I x=1;
        for(I i=0;i<M;i++){
            E[i]=x;L[x]=i;
            x=multiply(x,2);
            check((x==1)==(i==M-1));
        }
        for(I c=1;c<q;c++){
            C[0]=0;C[1]=c;
            I i=1;
            while(i<N&&C[i]){
                ++i;
                C[i]=mul(c,C[i-1])^C[i-2];
            }
            if(i==N&&C[i]==0)return;
        }
        abort();
    }
    bool canonical(I e)const{
        I x=e;
        for(int j=1;j<m;j++){
            x=((x<<1)&M) | (x>>(m-1));
            if(x<e)return false;
        }
        return true;
    }
    U rotate(U d)const{
        U x=d;
        for(int j=1;j<2*m;j++){
            x=((x<<1)&(U(M)*N)) | (x>>(2*m-1));
            d=min(x,d);
        }
        return d;
    }
    void run()const{
        vector<I> seen(q);
        I reps=0,base=0;
        U count=0;
        vector<I> allowed;
        for(I t=1;t<=q/2;t++)if(gcd(t,N)==(m%2?3u:1u))allowed.push_back(t);
        printf("m=%d tail=%u c=%u\n",m,tail,C[1]);
        for(I e=1;e<=M;e++){
            if(!canonical(e))continue;
            reps++;
            bool ok=true;
            seen[1]=e;
            for(I x=2;x<q;x+=2){
                I y=power(x,e)^power(x+1,e);
                if(seen[y]==e){ok=false;break;}
                seen[y]=e;
            }
            if(!ok)continue;
            base++;
            printf("e=%u",e);
            vector<I> R=allowed;
            count+=R.size();
            for(I j=1;j<=255;j+=2){
                I inv=power(C[j],M-e);
                size_t u=0;
                for(I t:R)if(seen[mul(inv,C[(j*t)%N])]!=e)R[u++]=t;
                R.resize(u);
            }
            for(I t:R){
                U d=e+U(M)*(U((e+N-t)%N)*((N+1)/2)%N);
                check(d%M==e&&d%N==t);
                printf(" %lu",rotate(d));
            }
            printf("\n");
        }
        printf("rotation_classes=%u APN_classes=%u lifts=%lu\n",reps,base,count);
        fflush(stdout);
    }
};
int main(){
    Field<16,45>().run();
    Field<17,9>().run();
    Field<18,39>().run();
    Field<19,39>().run();
    Field<20,9>().run();
    Field<21,5>().run();
    return 0;
}
