// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Adapted from ../dim35/sieve.cpp and ../dim35/finish.cpp.
#include "field33.hpp"
#include <omp.h>
constexpr I P=599479,H=7*P,R=2047,W=253,K=7*(P-1)/66;
static_assert(U(H)*R==M && K==63581);
I inv(I a,I m){
    int64_t x=a,y=m,u=1,v=0;
    while(y){
        auto k=x/y;
        x-=k*y;swap(x,y);
        u-=k*v;swap(u,v);
    }
    check(x==1);
    return (u+m)%m;
}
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
struct Entry {I a,b;};
struct Item {I i,a,b;U x;};
vector<Entry> L(H);
vector<Item> reps;
vector<I> bases, lifts;
array<int,R> slot,recip,divr,shiftby;
I pr[n],phase[P],label[P];
template<int k,int tail> array<bool,(1<<k)-1> smallAPN(){
    constexpr I m=(1<<k)-1;
    array<bool,m> ok{};
    I t[m+1],e[m+1];
    I v=1;
    for(I j=0;j<m;j++){
        t[j]=v;e[v]=j;
        v=(v<<1)^((v>>(k-1))*((1<<k)+tail));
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
constexpr I samples=200000;
U lowtab[65536],hightab[131072],input[samples];
U exp_field(U e){return mul(lowtab[e&65535],hightab[e>>16]);}
Normal normal;
void prepare(){
    field_test();
    auto a3=smallAPN<3,3>();
    auto a11=smallAPN<11,5>();
    slot.fill(-1);
    for(I s=0;s<R;s++){
        if(a11[s]){slot[s]=lifts.size();lifts.push_back(s);}
        I g=gcd(s,R);
        divr[s]=g;
        if(g!=R)recip[s]=inv(s/g,R/g);
        I b=s,c=s;
        for(int j=1;j<n;j++){
            c=2*c%R;
            if(c<b){b=c;shiftby[s]=j;}
        }
    }
    check(lifts.size()==W);
    lowtab[0]=hightab[0]=1;
    for(I i=1;i<65536;i++)lowtab[i]=mul(lowtab[i-1],2);
    U s=power(2,65536);
    for(I i=1;i<131072;i++)hightab[i]=mul(hightab[i-1],s);
    const Factor factors[]={7,23,89,P};
    auto idx=[&](U x){
        U z=0;
        for(auto& f:factors)z+=f.coord(x);
        z%=M;check(exp_field(z)==x);
        return z;
    };
    #pragma omp parallel for
    for(I j=0;j<samples;j++)input[j]=idx(exp_field(2*j+1)^1);
    for(I i=1;i<H;i++){
        if(!(i%P)||L[i].a)continue;
        reps.push_back({i,0,0,0});
        I j=i;
        for(int p=0;p<n;p++){
            check(!L[j].a&&!L[H-j].a);
            L[j].a=L[H-j].a=H;
            j=2*j%H;
        }
        check(j==i);
    }
    check(reps.size()==K);
    #pragma omp parallel for
    for(I z=0;z<K;z++){
        auto& it=reps[z];
        U w=exp_field(U(R)*it.i),t=idx(w^1);
        it.x=mul(w,power(w^1,M-1));
        it.a=t%H;it.b=t%R;
        I j=it.i;
        for(int p=0;p<n;p++){
            L[j]={I(t%H),I(t%R)};
            L[H-j]={I((t+M-U(R)*j)%H),I(t%R)};
            t=2*t%M;j=2*j%H;
        }
    }
    vector<bool> done(H);
    for(I z=1;z<H;z++)if(!done[z]&&a3[z%7]&&z%P){
        bases.push_back(z);
        I y=inv(z,H),x=z;
        for(int j=0;j<n;j++){
            done[x]=done[y]=true;
            x=2*x%H;y=2*y%H;
        }
    }
    check(bases.size()==27250);
    for(int p=0;p<n;p++)pr[p]=(U(1)<<p)%R;
    I num=0;
    for(I j=1;j<P;j++)if(!label[j]){
        ++num;
        I x=j;
        for(int p=0;p<n;p++){
            label[x]=num;phase[x]=(n-p)%n;
            x=2*x%P;
        }
    }
    check(num==18166);
}
struct Bucket {I pos=0, tag=0;};
struct Hit {I a,b,rot,prev;};
struct Sieve {
    vector<Bucket> head=vector<Bucket>(7*18167);
    vector<Hit> nodes=vector<Hit>(K+1);
    U row[W];
    void process(I d){
        fill(row,row+W,0);
        if(label[d%P]==1)return;
        I remaining=W;
        for(I pos=1;pos<=K;pos++){
            auto f=reps[pos-1];
            auto u=L[U(f.i)*d%H];
            I a=(u.a+H-U(f.a)*d%H)%H;
            I p=phase[a%P];
            I key=7*label[a%P]+((a%7)<<(p%3))%7;
            Bucket &cell=head[key];
            I j=cell.tag==d ? cell.pos : 0;
            cell={pos,d};
            I fa=pr[p]*f.b%R,ua=pr[p]*u.b%R;
            nodes[pos]={fa,ua,p,j};
            for(;j;){
                auto old=nodes[j];
                I h=(fa+R-old.a)%R,t=(ua+R-old.b)%R;
                I g=divr[h];
                if(t%g==0){
                    I step=R/g;
                    I res=(t/g)*recip[h]%step;
                    U w=U(pos)|(U(j)<<16)|(U((old.rot+n-p)%n)<<32);
                    for(;res<R;res+=step){
                        int s=slot[res];
                        if(s>=0&&!row[s]){
                            row[s]=w;
                            if(!--remaining)return;
                        }
                    }
                }
                j=old.prev;
            }
        }
    }
};
U derive(U d,U x){return power(x,d)^power(x^1,d);}
void verify(U d,U x,U y){check((x^y)>1&&derive(d,x)==derive(d,y));}
struct Finder {
    vector<U> slots=vector<U>(1<<17);
    U tag=0;
    void run(U d){
        if(++tag==4096){fill(slots.begin(),slots.end(),0);tag=1;}
        U base=exp_field(d),step=mul(base,base);
        for(I j=0;j<samples;j++,base=mul(base,step)){
            U v=normal(base^exp_field(prod(input[j],d)));
            I p=shiftby[v%R];
            U key=((v<<p)&M)|(v>>(n-p));
            U &t=slots[(key*0x9e3779b97f4a7c15ULL)>>(64-17)];
            U k=(tag<<33)|key;
            if((t>>18)==k){
                U x=exp_field(2*j+1),y=exp_field(2*(t&262143)+1);
                U dx=derive(d,x),dy=derive(d,y);
                for(int z=0;z<n;z++){
                    if(dx==dy&&(x^y)>1){verify(d,x,y);return;}
                    y=mul(y,y);dy=mul(dy,dy);
                }
            }
            t=(k<<18)|j;
        }
        fprintf(stderr,"unresolved %lu\n",d);abort();
    }
};
int main(){
    double t0=omp_get_wtime();
    prepare();
    const auto standard=standard33();
    I hinv=inv(H%R,R);
    U main_count=0,extra=0,survive=0;
    vector<U> good;
    #pragma omp parallel reduction(+:main_count,extra,survive)
    {
        Sieve c;
        Finder f;
        #pragma omp for schedule(dynamic,8)
        for(I z=0;z<bases.size();z++){
            if(z%2048==0)fprintf(stderr,"%u rows %.3fs\n",z,omp_get_wtime()-t0);
            I a=bases[z];
            c.process(a);
            for(I j=0;j<W;j++){
                I b=lifts[j];
                U d=a+U(H)*(((b+R-a%R)*hinv)%R);
                check(d<M&&d%R==b&&d%H==a);
                U w=c.row[j];
                if(w){
                    U x=reps.at((w&65535)-1).x,y=reps.at(((w>>16)&65535)-1).x;
                    for(U k=w>>32;k;k--)y=mul(y,y);
                    verify(d,x,y);main_count++;
                }else if(standard.contains(rot(d))){
                    #pragma omp critical
                    {good.push_back(d);}
                    survive++;
                }else{f.run(d);extra++;}
            }
        }
    }
    sort(good.begin(),good.end());
    set<U> covered;
    for(U d:good){
        covered.insert(rot(d));covered.insert(rot(inverse(d)));
        printf("survivor %lu\n",d);
    }
    check(standard==covered);
    printf("rows %zu lifts %zu checked %lu first %lu extra %lu survivors %lu rotations %zu\n",
            bases.size(),lifts.size(),main_count+extra+survive,main_count,extra,survive,covered.size());
    fprintf(stderr,"finished %.3fs\n",omp_get_wtime()-t0);
}
