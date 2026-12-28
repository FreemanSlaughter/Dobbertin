// Independent exclusion for {0,1,3,7}. Test all degree-64 subspace factors.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <vector>
#ifdef NDEBUG
#error "Use assertions."
#endif
constexpr int N=1<<17, M=N-1;
int main(){
    std::vector<int> exp(2*M),sq(N),z(N),w(N),base(N);
    int g=1;
    for(int i=0;i<M;i++){
        assert(g>0 && g<N && (i==0 || g!=1));
        exp[i]=exp[M+i]=g;
        g*=2; if(g>=N)g^=N+9;
    }
    assert(g==1);
    for(int i=0;i<M;i++)sq[exp[i]]=exp[2*i];
    int count=0, best=0, witnessB=0,witnessC=0;
    std::vector<int> hist(N);
    for(int x=1;x<N;x++){
        int x2 = sq[x], x3=0;
        // Evaluate X^3 by binary polynomial multiplication.
        for(int a=x,b=x2; b; b>>=1){
            if(b&1)x3^=a;
            a*=2; if(a>=N)a^=N+9;
        }
        z[x]=x3;
    }
    for(int i=0;i<M;i++){
        int x=exp[i];
        base[x]=exp[63*i%M]^exp[31*i%M]^exp[15*i%M]^exp[7*i%M];
    }
    for(int b=0;b<N;b++){
        int v=sq[b],weight=1;
        while(v>b){v=sq[v];weight++;}
        if(v<b)continue;
        count+=weight;
        int b2=sq[b];
        // Linear maps B X and B^2 X using high and low byte tables.
        int lo[256]={},hi[512]={},lo2[256]={},hi2[512]={};
        for(int k=0;k<17;k++){
            int p=1<<(k<8?k:k-8);
            auto tab=k<8?lo:hi;
            auto tab2=k<8?lo2:hi2;
            for(int i=0;i<p;i++){
                tab[i+p]=tab[i]^v;
                tab2[i+p]=tab2[i]^b2;
            }
            v*=2;if(v>=N)v^=N+9;
            b2*=2;if(b2>=N)b2^=N+9;
        }
        std::fill(hist.begin(),hist.end(),0);
        for(int x=1;x<N;x++){
            int c=base[x]^lo[x&255]^hi[x>>8]^lo2[z[x]&255]^hi2[z[x]>>8];
            if(++hist[c]>best){best=hist[c];witnessB=b;witnessC=c;}
        }
    }
    printf("B covered: %d. Largest nonzero-root count for P: %d, at B=%d C=%d.\n",count,best,witnessB,witnessC);
    assert(count==N && best<63);
}
