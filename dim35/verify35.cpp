// Independent verification of five-byte APN collision records in dimension 35.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++20 -mpclmul verify35.cpp -o verify35
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <immintrin.h>
#include <string_view>
#include <vector>

namespace {
using u = std::uint64_t;
using v = __uint128_t;
constexpr u n = 35, m = (u(1)<<n)-1, p = 122921, h = 71*p, r = 31*127;
static_assert(h*r == m && h == 8727391 && r == 3937);
void require(bool ok, const char* msg) {
    if (!ok) { std::fprintf(stderr, "Invalid data (%s)\n", msg); std::exit(2); }
}
bool prime(u x) {
    for (u j=2; j*j<=x; ++j) if (x%j==0) return false;
    return x>1;
}
u intpow(u x, u k, u mod) {
    u z=1;
    for (x%=mod; k; k>>=1,x=x*x%mod) if (k&1) z=z*x%mod;
    return z;
}
u join71(u a,u b) {
    // e == a mod 71, e == b mod p.
    static const u inv = intpow(p,69,71);
    return b+p*((a+71-b%71)*inv%71);
}
u minrot(u x, u mod, bool sign) {
    u ans=x;
    for (u i=0;i<n;++i) {
        ans=std::min(ans,x);
        if(sign) ans=std::min(ans,mod-x);
        x=x*2%mod;
    }
    return ans;
}
std::vector<u> bases() {
    // Rotation gives a unique normalization to +1 or -1 mod 71.
    std::vector<u> list;
    for (u j=1; j<p; ++j) {
        u inv=intpow(j,p-2,p);
        if(j>inv) continue;
        for(u a:{1,70}) {
            u x=minrot(join71(a,j),h,false), y=minrot(join71(a,inv),h,false);
            list.push_back(std::min(x,y));
        }
    }
    std::sort(list.begin(),list.end());
    require(list.size()==122922 && std::adjacent_find(list.begin(),list.end())==list.end(),"base rows");
    return list;
}
std::vector<u> indices() {
    std::vector<u> list;
    // For nonzero residues mod 71, signs and rotations normalize to 1.
    for (u j=0; j<p; ++j) list.push_back(minrot(join71(1,j),h,true));
    // The other orbits consist of multiples of 71.
    for (u j=1; j<p; ++j) if (minrot(j,p,true)==j) list.push_back(71*j);
    std::sort(list.begin(),list.end());
    require(list.size()==124677 && std::adjacent_find(list.begin(),list.end())==list.end(),"input indices");
    return list;
}

// Direct computations in binary polynomial coordinates for the small fields.
template<unsigned deg, unsigned low>
std::array<bool,(1u<<deg)-1> restrictions() {
    constexpr u order=(u(1)<<deg)-1;
    auto product=[](u a,u b){
        u z=0;
        for (;b;b>>=1) {
            if (b&1) z^=a;
            a<<=1;
            if (a>>deg) a^=(u(1)<<deg)|low;
        }
        return z;
    };
    std::array<bool,order> valid{};
    std::array<u,order+1> powers{};
    for(u x=1;x<=order;++x) powers[x]=1;
    for(u d=1;d<order;++d) {
        for(u x=1;x<=order;++x) powers[x]=product(powers[x],x);
        std::array<bool,order+1> seen{};
        valid[d]=true;
        for(u x=0;x<order;x+=2) {
            u value=powers[x]^powers[x+1];
            if(seen[value]) {valid[d]=false;break;}
            seen[value]=true;
        }
    }
    u x=1;
    for(u j=1;j<=order;++j){
        x=product(x,2);
        require((x==1)==(j==order),"subfield modulus");
    }
    return valid;
}
std::vector<u> residues() {
    auto a=restrictions<5,9>();  // T^5 + T^3 + 1
    auto b=restrictions<7,9>();  // T^7 + T^3 + 1
    require(std::count(a.begin(),a.end(),true)==25 && std::count(b.begin(),b.end(),true)==77,"restrictions");
    std::vector<u> list;
    for (u i=1;i<r;++i) if(a[i%31]&&b[i%127]) list.push_back(i);
    require(list.size()==1925,"residue count");
    return list;
}
u join(u a,u b) {
    static const u inv=intpow(h,30*126-1,r);
    return a+h*(((b+r-a%r)*inv)%r);
}

// Arithmetic in F_2[T]/(T^35+T^2+1), gamma=T.
inline u product(u a,u b) {
    v z=v(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
    u q=u(z>>35), t=(u(z)&m)^q^(q<<2);
    return (t&m)^((t>>35)*5);
}
u power(u a,u k){
    u z=1;
    for(;k;k>>=1,a=product(a,a)) if(k&1) z=product(z,a);
    return z;
}
std::array<u,1<<17> lo;
std::array<u,1<<18> hi;
void initialize(){
    require(power(2,m)==1,"field order");
    for(u q:{31,71,127,122921}){
        require(prime(q)&&power(2,m/q)!=1,"generator order");
        if (q==71||q==p)
            require(intpow(2,35,q)==1 && intpow(2,5,q)!=1 && intpow(2,7,q)!=1,"order of 2");
    }
    lo[0]=hi[0]=1;
    for(u i=1;i<lo.size();++i) lo[i]=product(lo[i-1],2);
    u step=power(2,lo.size());
    for(u i=1;i<hi.size();++i) hi[i]=product(hi[i-1],step);
}
inline u gamma_power(u index){
    return product(lo[index&((1u<<17)-1)],hi[index>>17]);
}
inline u exponent(u a,u b) {
    v w=v(a)*b;
    u z=u(w>>35)+(u(w)&m);
    return z>=m ? z-m : z;
}
// A temporary table of the cyclic subgroup of order h or r. Each lookup
// result used below is checked by a direct exponentiation in the full field.
struct Powers {
    std::vector<u> data;
    unsigned bits;
    u slot(u value) const { return (value*0x9e3779b97f4a7c15ULL)>>(64-bits); }
    Powers(u order,unsigned width): data(u(1)<<width),bits(width){
        u step=power(2,m/order),x=1;
        for(u j=0;j<order;++j){
            u pos=slot(x);
            while(data[pos]) pos=(pos+1)&(data.size()-1);
            data[pos]=(x<<24)|j;
            x=product(x,step);
        }
        require(x==1,"cyclic table");
    }
    u find(u value)const{
        u pos=slot(value);
        while(data[pos]>>24!=value) {
            require(data[pos]!=0,"table entry");
            pos=(pos+1)&(data.size()-1);
        }
        return data[pos]&((1u<<24)-1);
    }
};
struct Point { u a,b; };
std::vector<Point> inputs(){
    std::vector<Point> table;
    Powers large(h,24),small(r,13);
    for (u i:indices()) {
        u a=r*i, den=gamma_power(a)^1;
        u b=join(large.find(power(den,r)), small.find(power(den,h)));
        require(den>1 && power(2,b)==den && gamma_power(b)==den && power(2,a)==gamma_power(a),"field coordinates");
        table.push_back({a,b});
    }
    return table;
}
// D_d(x_i) = (gamma^(d*a_i)+1)/gamma^(d*b_i). Check by multiplication
// across the denominators, using independent field elements on each side.
inline bool collision(const Point& x,const Point& y,u d,unsigned k){
    u f=((d<<k)&m)|(d>>(35-k));
    u xl=gamma_power(exponent(d,x.a))^1, xr=gamma_power(exponent(d,x.b));
    u yl=gamma_power(exponent(f,y.a))^1, yr=gamma_power(exponent(f,y.b));
    return product(xl,yr)==product(yl,xr);
}
bool slow(const Point& x,const Point& y,u d,unsigned k){
    auto derivative=[d](const Point& point) {
        u a=power(2,point.a), t=product(a,power(a^1,m-1));
        return power(t,d)^power(t^1,d);
    };
    return derivative(x)==power(derivative(y),u(1)<<k);
}
} // namespace

int main(int argc,char**argv){
    const bool test=argc==2 && std::string_view(argv[1])=="--test";
    const bool pilot=argc==2 && std::string_view(argv[1])=="--pilot";
    require(test||pilot||argc==1,"usage: verify35 [--test|--pilot] < records.bin");
    initialize();
    const auto e=bases(), t=residues();
    const auto pts=inputs();
    std::fprintf(stderr,"rows %zu residues %zu inputs %zu\n",e.size(),t.size(),pts.size());
    std::array<unsigned char,5*1925> row;
    u unresolved=0;
    const u rows=pilot?1024:e.size();
    for(u j=0;j<rows;++j){
        if(!test) require(std::fread(row.data(),1,row.size(),stdin)==row.size(),"short input row");
        for(u k=0;k<t.size();++k){
            u d=join(e[j],t[k]);
            if(test){
                require(d<h*r && d%h==e[j] && d%r==t[k],"lift");
                if(j<10){
                    auto& a=pts[(j*1925+k)%pts.size()];
                    auto& b=pts[(j+53*k)%pts.size()];
                    require(collision(a,b,d,k%35)==slow(a,b,d,k%35),"test pair");
                    require(collision(a,a,d,0),"equal pair");
                }
                continue;
            }
            auto q=row.data()+5*k;
            u w=u(q[0])|(u(q[1])<<8)|(u(q[2])<<16)|(u(q[3])<<24)|(u(q[4])<<32);
            if(!w){
                std::printf("%llu\n",(unsigned long long)d);
                ++unresolved;
                continue;
            }
            u i0=w&131071, i1=(w>>17)&131071, shift=w>>34;
            require(i0<pts.size()&&i1<pts.size()&&i0!=i1&&shift<35,"collision labels");
            if(!collision(pts[i0],pts[i1],d,shift)){
                std::fprintf(stderr,"bad derivative at e=%llu t=%llu d=%llu\n",
                    (unsigned long long)e[j],(unsigned long long)t[k],(unsigned long long)d);
                return 2;
            }
            if(pilot&&k==0) require(slow(pts[i0],pts[i1],d,shift),"pilot direct field check");
        }
    }
    if(test){std::fprintf(stderr,"cross-checks passed\n");return 0;}
    require(std::fgetc(stdin)==EOF && !std::ferror(stdin),"trailing input or read error");
    require(std::fflush(stdout)==0,"output error");
    std::fprintf(stderr,"%s records %llu unresolved %llu\n",pilot?"pilot":"full",
                 (unsigned long long)(rows*t.size()),(unsigned long long)unresolved);
}
