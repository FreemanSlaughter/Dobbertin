// Finite chamber extension of quartic-dyadic/generate.cpp.
// Tables and interval decisions use integers. Floating point ranks candidates
// only in the final search, which is independently checked by verify.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <map>
#include <numeric>
#include <stdexcept>
#include <sstream>
#include <string>
#include <tuple>
#include <vector>
using namespace std;
using I = int64_t;
constexpr I bottom=997,top=1201,H=200;
constexpr I B=I(1)<<40,K=4096,cap=16*K,q=1099325578240LL;
using Point=array<I,3>;
using Row=array<I,5>;
using Powers=array<I,4>;

// Cost intervals on the four successive classes of row indices.
using Cost=array<I,4>;
vector<Cost> prices[6][6][6][3][3];
void load_catalog(){
    ifstream f("../catalog.csv");
    string line;
    if(!getline(f,line))throw logic_error("catalog.csv not found");
    while(getline(f,line)){
        replace(line.begin(),line.end(),',',' ');
        istringstream row(line);
        I u,v,w,j,k,l;
        Cost cost;
        if(!(row>>u>>v>>w>>j>>k>>l>>cost[0]>>cost[1]>>cost[2]>>cost[3]))
            throw logic_error("bad row");
        if(u<0||u>=6||v<0||v>=6||w<0||w>=6||
           j<0||j>=3||k<0||k>=3||l!=3-j-k)
            throw logic_error("bad index");
        for(auto v0:cost)if(v0<0||v0>=100*65536)
            throw logic_error("bad cost");
        prices[u][v][w][j][k].push_back(cost);
    }
}
array<I,cap+1> table{};
array<I,13> visits{},outside{},unresolved{};
vector<I> primes;
vector<Row> extra;
I discrete_count=0;
constexpr I bound(I p,I h){return 16*p-23*h;}
I center(I x,I m){return ((x+m/2)%m)-m/2;}

bool accepts(I p,I h,I m,const Point& v,I radius,I sign){
    I lo=0;
    for(auto x:v)lo=min(lo,sign*x-radius);
    // The least distance is exactly zero. Bound each of the others
    // by the corresponding ordered upper endpoint less lo.
    I full=table[min(cap,(K*bound(p,h))/(64*h))];
    I omit=m,sum=0;
    auto term=[&](I u){
        I z=(K*(m*bound(p,h)-64*p*(u-lo)))/(64*h*m);
        if(z<0)throw logic_error("width");
        return table[min(z,cap)];
    };
    for(auto x:v){
        I u=sign*x+radius;
        omit=min(omit,u);
        sum+=term(u);
    }
    sum+=term(0);
    return full+sum-term(min(I(0),omit))<B;
}

int remaining(I p,I m,const Point& x,bool interval,int signs){
    for(I h=1;h<=H;++h){
        I r=interval?h:0;
        if(8*r>=m)break;
        Point v{};
        I lo=0,hi=0;
        for(int j=0;j<3;++j){
            v[j]=center(h*x[j],m);
            lo=min(lo,v[j]-r);
            hi=max(hi,v[j]+r);
        }
        I width=64*p*(hi-lo);
        if(width>=m*bound(p,h))continue;
        if(width<m*(bound(p,h)-128*h))return 0;
        if((signs&1)&&accepts(p,h,m,v,r,1))signs^=1;
        if((signs&2)&&accepts(p,h,m,v,r,-1))signs^=2;
        if(!signs)break;
    }
    return signs;
}

void exact(I x,I y,I z,I n,int signs){
    for(I p:primes){
        auto least=[&](I i){return (i*p+n-1)/n;};
        I a=least(x),b=least(y),c=least(z);
        if(a*n>(x+1)*p || b*n>(y+1)*p || c*n>(z+1)*p)continue;
        if(a==0||a>=b||b>=c||a+b>c||a+c>p||b+c-a>p||2*c-b>p)continue;
        ++discrete_count;
        int w=remaining(p,p,{a,b,c},false,signs);
        if(w&1)extra.push_back({p,a,b,c,1});
        if(w&2)extra.push_back({p,a,b,c,-1});
    }
}

void cover(I x,I y,I z,int d,int signs){
    I n=I(1)<<d;
    ++visits[d];
    if(x>y+1||y>z+1||4*z>3*n||x+z>n||y+z-x>n+1||2*z-y>n+1||x+y>z+1){
        ++outside[d];return;
    }
    signs=remaining(bottom,2*n,{2*x+1,2*y+1,2*z+1},true,signs);
    if(!signs)return;
    ++unresolved[d];
    if(d==11){
        exact(x,y,z,n,signs);
        return;
    }
    for(I i=0;i<8;++i)cover(2*x+(i>>2),2*y+((i>>1)&1),2*z+(i&1),d+1,signs);
}


map<Powers,I> square_coeff;
void setup(){
    table[0]=B;
    for(I k=1;k<=cap;++k)
        table[k]=I((__int128(table[k-1])*q+B-1)/B);
    for(I p=bottom;p<top;++p){
        bool prime=true;
        for(I v=2;v*v<=p;++v)if(p%v==0)prime=false;
        if(prime)primes.push_back(p);
    }
    map<Powers,I> coef;
    for(I a=1;a<81;++a){
        Powers k{};
        I fact=1,m=0;
        for(I v=a,j=0;j<4;v/=3,++j){
            k[j]=v%3;m+=k[j];
            if(k[j]==2)fact*=2;
        }
        I w=1;
        for(I b=2;b<=m;++b)w*=b;
        coef[k]=w/fact;
    }
    for(auto [a,f]:coef)for(auto [b,g]:coef){
        Powers k{};
        for(I j=0;j<4;++j)k[j]=a[j]+b[j];
        square_coeff[k]+=f*g;
    }
}

pair<I,I> find_multiplier(const Row& row){
    auto [p,a,b,c,sign]=row;
    double best=double(p);
    pair<I,I> result{};
    for(I h=1;h<=H;++h){
        Powers pos={0,center(p*h+h*sign*a,p),
                      center(p*h+h*sign*b,p),center(p*h+h*sign*c,p)};
        sort(pos.begin(),pos.end());
        I low=pos[0],g=h;
        for(auto& x:pos){x-=low;g=gcd(x,g);}
        if(g!=1||pos[3]*4>=p)continue;
        map<I,double> grouped;
        double Z=0;
        for(auto x:pos){
            double weight=exp2(double(x)/h);
            grouped[x%h]+=weight;Z+=weight;
        }
        double base=4*h*log2(Z);
        if(base>=p)continue;
        double powers[4][5]{};
        I j=0;
        for(auto [r,y]:grouped){
            powers[j][0]=1;
            for(I i=1;i<=4;++i)powers[j][i]=powers[j][i-1]*(y/Z)*(y/Z);
            ++j;
        }
        while(j<4)powers[j++][0]=1;
        double f[17]{};
        for(auto [k,v]:square_coeff){
            I m=accumulate(k.begin(),k.end(),I(0));
            double u=double(v)*v;
            for(j=0;j<4;++j)u*=powers[j][k[j]];
            f[m]+=u;
        }
        for(I m=2;m<=16;++m)if(m!=4)
            f[m]*=(exp2(m-4)-exp2(4-m))/(2*(m-4)*.693);
        for(I num=12;num<=80;++num){
            double tt=(num/16.)*(num/16.);
            double val=0;
            for(I m=16;m>=2;--m)val=val*tt+f[m];
            double score=base+h*.5*log2(val/(tt*tt));
            if(score<best){best=score;result={h,num};}
        }
    }
    return result;
}

I lookup(const Row& row){
    auto [p,a,b,c,sign]=row;
    for(I h=2;h<=H;++h){
        Powers x{0,center(p*h+h*sign*a,p),center(p*h+h*sign*b,p),
                 center(p*h+h*sign*c,p)};
        sort(x.begin(),x.end(),greater<>());
        I low=x[3];
        for(auto& v:x)v-=low;
        if(x[0]*4>=p||x[0]>=6*h)continue;
        I d0=x[0]/h,d1=x[1]/h,d2=x[2]/h;
        for(auto& v:x)v%=h;
        if(!x[0]||x[0]==x[1]||x[0]==x[2])continue;
        if(gcd(gcd(x[0],h),gcd(x[1],x[2]))>1)continue;
        array<int,3> o{0,1,2};
        sort(o.begin(),o.end(),[&](int i,int j){
            return x[i]>x[j]||(x[i]==x[j]&&i<j);
        });
        auto [i,j,k]=o;
        for(auto t:prices[d0][d1][d2][i][j]){
            I z=t[0]*(h-x[i])+t[1]*(x[i]-x[j])+t[2]*(x[j]-x[k])+t[3]*x[k];
            if(z<p*65536)return h;
        }
    }
    return 0;
}

int main(){
    setup();
    load_catalog();
    cover(0,0,0,0,3);
    ofstream summary("cover.csv");
    summary<<"target,depth,visited,outside,residual\n";
    for(int d=0;d<13;++d)if(visits[d])
        summary<<bottom<<","<<d<<","<<visits[d]<<","
               <<outside[d]<<","<<unresolved[d]<<"\n";
    sort(extra.begin(),extra.end());
    ofstream moments("moments.csv");
    moments<<"p,a,b,c,sign,e,numerator\n";
    ofstream merged("need.csv");
    merged<<"p,a,b,c,sign\n";
    ofstream choices("choices.csv");
    choices<<"first,multipliers\n";
    string digits="0123456789abcdef";
    I groups=0,reused=0,pos=0;
    for(const auto& row:extra){
        I multiplier=lookup(row);
        if(pos%1024==0){
            if(pos)choices<<"\n";
            choices<<pos<<",";
        }
        ++pos;
        choices<<digits[multiplier>>4]<<digits[multiplier%16];
        if(multiplier){++reused;continue;}
        auto [h,t]=find_multiplier(row);
        if(!h){
            for (int i=0;i<5;++i) merged<<(i?",":"")<<row[i];
            merged<<"\n";
            ++groups;
        }else{
            for(auto v:row)moments<<v<<",";
            moments<<h<<","<<t<<"\n";
        }
    }
    choices<<"\n";
    cout<<discrete_count<<" discrete supports, "<<reused<<" catalog, "
        <<I(extra.size())-groups-reused
        <<" scalar and "<<groups<<" signed residuals\n";
    if(!summary||!moments||!merged||!choices)throw logic_error("candidate list");
}
