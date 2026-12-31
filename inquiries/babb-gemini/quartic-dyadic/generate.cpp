// Deterministic cover and fourth-moment witnesses.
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
#include <tuple>
#include <vector>
using namespace std;
using I = int64_t;
constexpr I bottom=1471,top=1900,H=200;
constexpr I B=I(1)<<40,K=4096,cap=16*K,q=1099325578240LL;
using Point=array<I,3>;
using Row=array<I,5>;
using Powers=array<I,4>;
array<I,cap+1> table{};
array<I,24> visits[2],outside[2],unresolved[2];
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

void cover(I x,I y,I z,int d,int signs,int phase){
    I n=I(1)<<d;
    ++visits[phase][d];
    if(x>y+1||y>z+1||4*z>3*n||x+z>n||y+z-x>n+1||2*z-y>n+1||x+y>z+1){
        ++outside[phase][d];return;
    }
    signs=remaining(phase?top:bottom,2*n,{2*x+1,2*y+1,2*z+1},true,signs);
    if(!signs)return;
    ++unresolved[phase][d];
    if(!phase&&d==12){
        exact(x,y,z,n,signs);
        cover(x,y,z,d,signs,1);
        return;
    }
    if(d>=18)throw logic_error("incomplete cover");
    for(I i=0;i<8;++i)cover(2*x+(i>>2),2*y+((i>>1)&1),2*z+(i&1),d+1,signs,phase);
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

// The six short patterns in the paper. In each tuple the first three
// entries are e, greedy step and d. The last four are radius numerators.
constexpr array<array<I,7>,6> patterns={{
    {55,1,30,12,15,19,25},
    {42,11,40,3,3,4,6},
    {113,1,20,60,72,89,109},
    {105,23,25,58,74,90,105},
    {104,17,25,61,72,88,110},
    {108,11,25,58,73,90,105}
}};
void grouped(ostream& file, const Row& row, I index){
    const auto params=patterns.at(index);
    const I e=params[0],step=params[1],p=row[0];
    Powers u={0,0,0,0};
    for(I i=1;i<4;++i)u[i]=center(e*(p+row[4]*row[i]),p);
    const I base=*min_element(u.begin(),u.end());
    for(auto& v:u)v-=base;
    vector<I> chosen;
    vector<bool> used(e,false);
    for(I i=0;i<e;++i){
        const I j=i*step%e;
        bool available=true;
        for(auto x:u)if(used[(j+e-x%e)%e])available=false;
        if(available){
            chosen.push_back(j);
            for(auto x:u)used[(j+e-x%e)%e]=true;
        }
    }
    sort(chosen.begin(),chosen.end());
    for(auto v:row)file<<v<<",";
    for(I i=0;i<7;++i)if(i!=1)file<<params[i]<<",";
    for(I j:chosen)file<<(j==0?"":" ")<<j;
    file<<"\n";
}

int main(){
    setup();
    cover(0,0,0,0,3,0);
    ofstream summary("cover.csv");
    summary<<"target,depth,visited,outside,residual\n";
    for(int phase:{0,1})for(int d=0;d<19;++d)if(visits[phase][d])
        summary<<(phase?top:bottom)<<","<<d<<","<<visits[phase][d]<<","
               <<outside[phase][d]<<","<<unresolved[phase][d]<<"\n";
    sort(extra.begin(),extra.end());
    ofstream moments("moments.csv");
    moments<<"p,a,b,c,sign,e,numerator\n";
    ofstream merged("groups.csv");
    merged<<"p,a,b,c,sign,e,d,R0,R1,R2,R3,selected\n";
    I groups=0;
    for(const auto& row:extra){
        auto [h,t]=find_multiplier(row);
        if(!h){
            grouped(merged,row,groups);
            cout<<"Group:";
            for(auto v:row)cout<<" "<<v;
            cout<<"\n";++groups;
        }else{
            for(auto v:row)moments<<v<<",";
            moments<<h<<","<<t<<"\n";
        }
    }
    cout<<discrete_count<<" discrete supports, "<<extra.size()-groups
        <<" scalar and "<<groups<<" grouped witnesses\n";
    if(groups!=6||!summary||!moments||!merged)throw logic_error("candidate list");
}
