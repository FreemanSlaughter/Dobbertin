// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Enumerate dimension 35 lifts using collisions on a subgroup.
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <vector>
#include <omp.h>
using namespace std;
using U=uint64_t;
using I=uint32_t;
using V=__uint128_t;
constexpr int N=35;
constexpr U M=(U(1)<<N)-1;
constexpr I P=122921, H=71*P, R=31*127, W=1925, K=(H-1)/70;
static_assert(U(H)*R==M && K==124677);
void check(bool b){if(!b)abort();}
U mul(U a,U b){
    U r=0;
    for(;b;b>>=1){
        if(b&1)r^=a;
        a=(a<<1)^((a>>34)*(M+6));
    }
    return r;
}
U power(U x,U e){
    U v=1;
    for(;e;e>>=1,x=mul(x,x))if(e&1)v=mul(v,x);
    return v;
}
I inv(I a,I m){
    int64_t x=a,y=m,u=1,v=0;
    while(y){
        auto q=x/y;
        x-=q*y;swap(x,y);
        u-=q*v;swap(u,v);
    }
    check(x==1);
    return (u+m)%m;
}
// Coordinate tables in the four fixed cyclic factors of this field.
struct Factor {
    I p;
    U unit;
    vector<pair<U,I>> table;
    Factor(I d):p(d),unit(M/p*inv(M/p%p,p)){
        U g=power(2,M/p),x=1;
        for(I j=0;j<p;j++){table.emplace_back(x,j);x=mul(x,g);}
        check(x==1);sort(table.begin(),table.end());
        for(I j=1;j<p;j++)check(table[j-1].first!=table[j].first);
    }
    U coord(U x) const{
        U y=power(x,M/p);
        auto it=lower_bound(table.begin(),table.end(),pair<U,I>{y,0});
        check(it!=table.end()&&it->first==y);
        return unit*it->second;
    }
};
struct Entry { I a,b; };
vector<Entry> L(H);
struct Item { I i,a,b; };
vector<Item> reps;
vector<I> bases;
array<int,R> slot,recip,divr;
I pm[N],pr[N],phase[71],extra[P],norm[P];
template<int n,int tail> array<bool,(1<<n)-1> smallAPN(){
    constexpr I m=(1<<n)-1;
    array<bool,m> ok{};
    I t[m+1],e[m+1];
    I v=1;
    for(I j=0;j<m;j++){
        t[j]=v;e[v]=j;
        v=(v<<1)^((v>>(n-1))*((1<<n)+tail));
        check(v!=1||j==m-1);
    }
    check(v==1);
    for(I d=1;d<m;d++){
        bool seen[m+1]{};
        seen[1]=true;
        ok[d]=true;
        for(I x=2;x<m;x+=2){
            I y=t[(d*e[x])%m]^t[(d*e[x+1])%m];
            if(seen[y]){ok[d]=false;break;}
            seen[y]=true;
        }
    }
    return ok;
}
void prepare(){
    auto a5=smallAPN<5,5>();
    auto a7=smallAPN<7,3>();
    slot.fill(-1);
    int k=0;
    for(I s=0;s<R;s++){
        if(a5[s%31]&&a7[s%127])slot[s]=k++;
        I g=gcd(s,R);
        divr[s]=g;
        if(g!=R)recip[s]=inv(s/g,R/g);
    }
    check(k==W);
    check(power(2,M)==1);
    const Factor factors[]={31,71,127,P};
    for(I i=1;i<H;i++){
        if(L[i].a||L[i].b)continue;
        reps.push_back({i,0,0});
        I j=i;
        for(int p=0;p<N;p++){
            check(!L[j].a&&!L[H-j].a);
            L[j].a=L[H-j].a=H;
            j=2*j%H;
        }
        check(j==i);
    }
    check(reps.size()==K);
    const U generator=power(2,R);
    #pragma omp parallel for schedule(static)
    for(I z=0;z<K;z++){
        auto &it=reps[z];
        U x=power(generator,it.i)^1, idx=0;
        for(auto &f:factors)idx+=f.coord(x);
        idx%=M;check(power(2,idx)==x);
        it.a=idx%H;it.b=idx%R;
        I j=it.i;
        for(int p=0;p<N;p++){
            L[j]={I(idx%H),I(idx%R)};
            L[H-j]={I((idx+M-U(R)*j)%H),I(idx%R)};
            idx=2*idx%M;j=2*j%H;
        }
    }
    // Select bases up to multiplication by 2 and inversion.
    vector<bool> done(H);
    for(I z=1;z<H;z++)if(!done[z]&&z%71&&z%P){
        bases.push_back(z);
        I y=inv(z,H),x=z;
        for(int j=0;j<N;j++){
            done[x]=done[y]=true;
            x=2*x%H;y=2*y%H;
        }
    }
    check(bases.size()==122922);
    for(I p=0;p<N;p++){
        pm[p]=(U(1)<<p)%P;pr[p]=(U(1)<<p)%R;
        I i=(U(1)<<p)%71;
        phase[i]=phase[71-i]=(N-p)%N;
    }
    I num=0;
    for(I j=1;j<P;j++)if(!norm[j]){
        ++num;
        I x=j;
        for(I p=0;p<N;p++){
            norm[x]=num;extra[x]=(N-p)%N;
            x=2*x%P;
        }
    }
    check(num==3512);
}


using Row=array<U,W>;
struct Bucket {I pos=0, tag=0;};
struct Hit {I a,b,rot,prev;};
struct Sieve {
    vector<Bucket> head=vector<Bucket>(2*P+3514);
    vector<Hit> nodes=vector<Hit>(K+1);
    Row row;
    int process(I d){
        row.fill(0);
        // Large buckets at +1 and -1 are left to the direct checker.
        if(d==1||d==338783)return W;
        I remaining=W;
        for(I pos=1;pos<=K;pos++){
            auto f=reps[pos-1];
            auto u=L[U(f.i)*d%H];
            I a=(u.a+H-U(f.a)*d%H)%H;
            I p=phase[a%71];
            I key;
            if(a%71){
                key=U(a)*pm[p]%P;
                if((U(a%71)<<p)%71!=1)key+=P;
            }else{
                p=extra[a%P];
                key=2*P+norm[a%P];
            }
            Bucket &cell=head[key];
            I j=cell.tag==d ? cell.pos : 0;
            cell={pos,d};
            I fa=pr[p]*f.b%R, ua=pr[p]*u.b%R;
            nodes[pos]={fa,ua,p,j};
            for(;j;){
                auto old=nodes[j];
                I h=(fa+R-old.a)%R,t=(ua+R-old.b)%R;
                I g=divr[h];
                if(t%g==0){
                    I step=R/g;
                    I res=(t/g)*recip[h]%step;
                    U w=U(pos-1)|(U(j-1)<<17)|(U((old.rot+N-p)%N)<<34);
                    for(;res<R;res+=step){
                        int s=slot[res];
                        if(s>=0&&!row[s]){
                            row[s]=w;
                            if(!--remaining)return 0;
                        }
                    }
                }
                j=old.prev;
            }
        }
        return remaining;
    }
};
int main(int argc,char**argv){
    double t0=omp_get_wtime();
    prepare();
    I start=argc>=2?atoi(argv[1]):0;
    I end=argc>=3?atoi(argv[2]):bases.size();
    check(start<end&&end<=bases.size());
    fprintf(stderr,"Prepared %.2fs. rows [%u,%u)\n",omp_get_wtime()-t0,start,end);
    U unresolved=0;
    constexpr I step=1024;
    vector<vector<uint8_t>> buf(step,vector<uint8_t>(5*W));
    vector<I> miss(step);
    #pragma omp parallel
    {
        Sieve c;
        for(I z=start;z<end;z+=step){
            I n=min(end-z,step);
            #pragma omp for schedule(dynamic,1)
            for(I j=0;j<n;j++){
                miss[j]=c.process(bases[z+j]);
                auto out=buf[j].data();
                for(auto w:c.row){
                    for(int b=0;b<5;b++)*out++=uint8_t(w>>(8*b));
                }
            }
            #pragma omp single
            {
                for(I i=0;i<n;i++){
                    unresolved+=miss[i];
                    check(fwrite(buf[i].data(),1,5*W,stdout)==5*W);
                }
                check(fflush(stdout)==0);
                fprintf(stderr,"%u %lu %.2fs\n",z+n,unresolved,omp_get_wtime()-t0);
            }
        }
    }
    return 0;
}
