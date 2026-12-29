// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -std=c++17 -O3 layers.cpp -o /tmp/layers
#include <algorithm>
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <numeric>
#include <vector>
using namespace std;
using ll=long long;
struct Layers {
    int n,k,q,M,mod;
    vector<int> lg,ex,wt,reps,norm,inv,T,G;
    int rot(int x) const {return ((x<<1)&M)|(x>>(n-1));}
    // Arithmetic in (Z/8)[X]/(monic primitive polynomial).
    using Poly=vector<int>;
    Poly mul(const Poly&a,const Poly&b) const {
        Poly c(n+n);
        for(int i=0;i<n;i++)for(int j=0;j<n;j++)c[i+j]+=a[i]*b[j];
        for(int i=2*n-2;i>=n;i--)for(int j=0;j<n;j++)if(mod>>j&1)c[i-n+j]-=(c[i]&7);
        c.resize(n); for(auto &x:c)x&=7; return c;
    }
    explicit Layers(int n):n(n),k((n-1)/2),q(1<<n),M(q-1),lg(q),ex(M),wt(q),
          norm(q),inv(q),T(M),G(M) {
        for(int i=2;i*i<=n;i++)assert(n%i);
        for(mod=q+1;mod<2*q;mod+=2){
            int x=1,i=0;
            do {
                ex[i]=x;lg[x]=i++;
                x<<=1;if(x>=q)x^=mod;
            }while(x!=1&&i<M);
            if(i==M&&x==1)break;
        }
        assert(mod<2*q);
        for(int a=1;a<M;a++){
            wt[a]=__builtin_popcount(a);
            int j=a;
            for(int b=rot(a);b!=a;b=rot(b))j=min(j,b);
            norm[a]=j; if(j==a)reps.push_back(a);
            if(gcd(a,M)==1) {
                ll u=a,v=M,s=1,t=0;
                while(v){ll h=u/v;u-=h*v;swap(u,v);s-=h*t;swap(s,t);}
                inv[a]=(s+M)%M;
            }
        }
        Poly X(n),one(n);one[0]=X[1]=1;
        for(int j=0;j<n;j++)X=mul(X,X); // X^q is the Teichmuller lift mod 8
        Poly x=one;
        vector<int> c(M);
        for(int i=0;i<M;i++){c[i]=x[0];x=mul(x,X);}
        assert(x==one);
        for(int i=0;i<M;i++){
            int y=i;
            for(int j=0;j<n;j++){T[i]+=c[y];y=rot(y);}
            T[i]&=7;
        }
        vector<int> odd(4*M+1,1);
        for(int j=1;j<=4*M;j++)odd[j]=odd[j-1]*(j>>__builtin_ctz(j))&7;
        auto choose=[&](int a,int b){
            int v=__builtin_popcount(b)+__builtin_popcount(a-b)-__builtin_popcount(a);
            if(v>=3)return 0;
            return odd[a]*odd[b]*odd[a-b]*(1<<v)&7;
        };
        int g1=0; for(int i=0;i<M;i++)if(T[i]&1)g1-=c[(M-i)%M]; g1&=7;
        assert((g1&3)==1);G[0]=1;
        for(int a=1;a<M;a++){
            if(wt[a]==1){G[a]=g1;continue;}
            int x=a>>__builtin_ctz(a); // rotate until low bit set
            int v=x-1;
            int J=0;
            for(int i=4;i<=4*(M-v);i+=M)J+=choose(4*(M-v),i);
            J=J*M&7;
            assert(J&1);
            G[a]=(g1*G[v]*J)&7; // units modulo 8 are self-inverse
            int adj=wt[a&rot(a)];
            assert((G[a]&3)==((wt[a]-1+adj)%2?3:1));
        }
    }
    void run(bool full) const {
        int checked=0;
        int tested[2]={},bad[2]={},strict[2]={},single[2]={};
        for(int d:reps)if(inv[d] && d<=norm[inv[d]]){
            int lam=n;vector<int> features;
            for(int a:reps){
                int e=M-ll(a)*d%M;
                int w=wt[a]+wt[e];
                if(w<k-1){lam=w;break;}
                lam=min(lam,w); if(w<=k+1)features.push_back(a);
            }
            if(lam<k-1||lam>k)continue;
            int r=k-lam;
            ++tested[r];
            vector<unsigned char> R(reps.size()+1); // a=1, followed by one exponent per orbit
            int f=0;bool unit=true;
            for(int a:features) {
                int e=M-ll(a)*d%M;
                int l=wt[a]+wt[e]-lam;
                if(!l){f++;if(!inv[a])unit=false;}
                int factor=(G[a]*G[e]*(M&7)*(1<<l))&7;
                R[0]+=factor*T[0];
                for(size_t i=0;i<reps.size();i++){
                    ll z=ll(reps[i])*e;
                    int j=(z&M)+(z>>n); if(j>=M)j-=M;
                    R[i+1]+=factor*T[j];
                }
            }
            if(f==1&&unit)single[r]++;
            if(full || tested[r]%127==1 || (d==41&&n==17)){
                checked++;
                vector<int> W(q); W[0]=1;
                for(int i=0;i<M;i++)W[ex[i]]=(T[ll(i)*d%M]&1)?-1:1;
                for(int h=1;h<q;h*=2)
                  for(int i=0;i<q;i+=2*h)for(int j=i;j<i+h;j++){
                    int z=W[j+h];W[j+h]=W[j]-z;W[j]+=z;
                  }
                for(size_t a=0;a<R.size();a++){
                    int loga=a?reps[a-1]:0;
                    int y=0;
                    for(int i=0;i<n;i++)if(T[(loga+i)%M]&1)y|=1<<i;
                    int mask=(1<<(k+2))-1;
                    assert(((W[y]-(R[a]<<lam))&mask)==0);
                }
            }
            int b=1<<r,mask=4*b-1;
            vector<int> counts(2*b+1);
            counts[0]=1; // a=0
            for(size_t i=0;i<R.size();i++){
                int v=R[i];
                counts[min(v&mask,(-v)&mask)]+=i?n:1;
            }
            ll cap=0;
            auto score=[&](ll u){return u*u*(10*b*b-u*u);};
            for(int j=0;j<=2*b;j++)cap+=max(score(j),score(4*b-j))*counts[j];
            ll need=12LL*q*b*b*b*b;
            if(cap<need)bad[r]++;
            int t=0;
            while(((t*(1<<lam)-2)%n)||((t-R[0])&mask))t++;
            int alt=t-4*b*n;
            if(abs(alt)<t)t=alt;
            cap-=max(score(R[0]&mask),score((-R[0])&mask))-score(t);
            if(cap<need)strict[r]++;
            if(d==41&&n==17){
              printf("n=17 d=41 R1=%d t=%d bins",R[0]&mask,t);for(int v:counts)printf(" %d",v);puts("");
            }
        }
        for(int i=0;i<2;i++)printf("n=%d mod=%d deficit=%d tested=%d single=%d excluded=%d anchored=%d\n",n,mod,i,tested[i],single[i],bad[i],strict[i]);
        printf("n=%d FWHT comparisons=%d\n",n,checked);fflush(stdout);
    }
};
int main(int argc,char**argv){
#ifdef NDEBUG
    return 2;
#endif
    if(argc>1){
        int n=atoi(argv[1]);if(n<7||n>19)return 2;
        Layers(n).run(argc>2);return 0;
    }
    for(int n:{7,11,13,17,19})Layers(n).run(n<=13);
}
