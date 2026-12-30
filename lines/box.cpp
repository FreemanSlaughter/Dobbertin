// Exact additive cross tests on the boxes in higher/.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main higher_main
#include "../higher/verify.cpp"
#undef main
#pragma GCC diagnostic pop

using Vec = std::array<long long,7>;
const int inf = 100000;
struct Cross {
    Vect p,q;
    int dist[7]{},cost[7]{},order[7]{};
    Vec slope[7],f[7],g[7];
    Cross(Vect P,Vect Q, Z ratio):p(P),q(Q){
        for(int i=0;i<N;i++){
            int z=ratio[i]-(i?0:ratio[N]);
            cost[i]=z ? i+N*countr_zero(unsigned(z)) : inf;
            dist[i]=i ? cost[i] : 0;
            order[i]=i;
        }
        for(int k=0;k<N;k++)for(int i=0;i<N;i++)for(int j=1;j<N;j++)
            dist[(i+j)%N]=min(dist[(i+j)%N],dist[i]+cost[j]);
        for(int i=1;i<N;i++)for(int j=i;j>0&&dist[order[j-1]]>dist[order[j]];--j)
            swap(order[j-1],order[j]);
        for(int i=0;i<N;i++)for(int k=0;k<N;k++)
            slope[i][k]=coeff(p,i,k)-coeff(q,i,k);
    }
    bool connected() const{return dist[1]<inf;}
    // Project characters along the two slope rows using integral minors.
    void project(int j){
        const Vec &x=slope[0],&y=slope[j];
        int a=0,b=0;
        while(a<N&&!x[a])++a;
        assert(a<N);
        while(b<N&&x[a]*y[b]==x[b]*y[a])++b;
        assert(b<N);
        auto D=x[a]*y[b]-x[b]*y[a];
        auto lift=[&](Vect base,int i){
            Vec r{};
            long long u=coeff(base,i,a)*y[b]-coeff(base,i,b)*y[a];
            long long v=x[a]*coeff(base,i,b)-x[b]*coeff(base,i,a);
            assert(dist[i]/N<=39);
            for(int k=0;k<N;k++){
                auto w=coeff(base,i,k)*D-x[k]*u-y[k]*v;
                assert(abs(w)<100000);
                r[k]=w*(1LL<<(dist[i]/N));
            }
            return r;
        };
        for(int i=0;i<N;i++)if(dist[i]<=dist[j]){
            f[i]=lift(p,i);
            g[i]=lift(q,i);
        }
    }
    static void times(vector<Vec>&r,const Vec&u,const Vec&v){
        if(u==v){r.clear();return;}
        int k=r.size();
        r.resize(2*k);
        for(int a=0;a<k;a++)for(int i=0;i<N;i++)
            r[a+k][i]=r[a][i]+(u[i]-v[i]);
    }
    bool passes(int j){
        project(j);
        // The denominator is the product over all intermediate distances.
        // At each vertex propagate the numerator with the unused factors.
        vector<Vec> dp[7];
        dp[0].push_back({});
        for(int b=1;b<N;b++){
            int y=order[b];
            auto &dst=dp[y];
            for(int a=0;a<b;a++){
                int x=order[a];
                if(dist[x]+cost[(y+N-x)%N]!=dist[y])continue;
                auto r=dp[x];
                times(r,f[x],g[y]);
                for(int c=a+1;c<b;c++)times(r,f[order[c]],g[order[c]]);
                dst.insert(dst.end(),r.begin(),r.end());
            }
            sort(dst.begin(),dst.end());
            int k=0;
            for(int i=0;i<int(dst.size());i++){
                if(k&&dst[k-1]==dst[i])--k;
                else dst[k++]=dst[i];
            }
            dst.resize(k);
            if(y==j)return k>0;
        }
        abort();
    }
};
int main(int argc,char**argv) {
    assert(argc==4);
    N=atoi(argv[1]);
    assert(N>=3&&N<=7);
    census(atoi(argv[2]),atoi(argv[3]));
    int split=0,first=0,second=0,failed=0;
    for(const auto&e:pairs_){
        auto p=polys[e.a],q=polys[abs(e.b)-1];
        int sign=e.b<0?-1:1;
        auto x=reduced(mult(p.c,q.adj),q.norm*sign);
        auto y=reduced(mult(q.c,p.adj),p.norm*sign);
        if(sign<0)for(auto&c:q.c)c=-c;
        if(y<x){swap(x,y);swap(p,q);}
        assert(x==e.v);
        Cross graph(p.c,q.c,x);
        if(!graph.connected()){split++;continue;}
        int g=N;
        auto test=[&](Cross&c){
            for(int j=1;2*j<=N&&g!=1;j++)
                if(gcd(g,j)<g&&c.passes(j)&&c.passes(N-j))
                    g=gcd(g,j);
        };
        test(graph);
        if(g==1){first++;continue;}
        Cross inverse(q.c,p.c,y);
        assert(inverse.connected());
        test(inverse);
        if(g==1){second++;continue;}
        failed++;
        for(int i=0;i<=N;i++)cout<<x[i]<<',';
        cout<<g<<'\n';
    }
    cerr<<N<<" total="<<pairs_.size()<<" disconnected="<<split
        <<" direct="<<first<<" added="<<second<<" residual="<<failed<<'\n';
}
