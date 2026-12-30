// Search for collisions of the quartic formula 1 + theta^2 - theta^3.
// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++20 -mpclmul eliminate.cpp -o eliminate
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <immintrin.h>
#include <iostream>
#include <string>
#include <vector>
using U = std::uint64_t;
using V = __uint128_t;
inline V clmul(U x,U y){
    return V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),_mm_cvtsi64_si128(y),0));
}
int n, e, W, R;
U tail, mask;
struct F {
    std::array<U,4> c{};
    F(U x=0) {c[0]=x;}
    bool operator==(const F&)const=default;
    F& operator+=(const F& y){
        for(int i=0;i<W;i++) c[i]^=y.c[i];
        return *this;
    }
    F operator+(const F& y)const{F x=*this;return x+=y;}
    static F reduce(U* v){
        F z;
        while(true){
            U carry=0;
            bool nonzero=false;
            for(int i=0;i<W;i++){
                U q=(v[i+W-1]>>R)^(v[i+W]<<(64-R));
                nonzero|=q!=0;
                V t=clmul(q,tail);
                z.c[i]=v[i]^carry^U(t);carry=U(t>>64);
            }
            if(!nonzero)return z;
            z.c[W-1]^=v[W-1]&~mask;
            for(int i=0;i<W;i++) v[i]=z.c[i];
            std::fill(v+W,v+2*W,0);
            v[W]=carry;
        }
    }
    F square()const{
        U v[8];
        for(int i=0;i<W;i++){
            V t=clmul(c[i],c[i]);v[i*2]=U(t);v[i*2+1]=U(t>>64);
        }
        return reduce(v);
    }
    F operator*(const F& y)const{
        U v[8]={};
        for(int i=0;i<W;i++)if(c[i])for(int j=0;j<W;j++){
            V t=clmul(c[i],y.c[j]);v[i+j]^=U(t);v[i+j+1]^=U(t>>64);
        }
        return reduce(v);
    }
    F fr(int b)const{F x=*this;while(b-->0)x=x.square();return x;}
    F inv()const{
        assert(*this!=0);
        F x=*this;
        for(int i=1;i<n-1;i++)x=x.square()*(*this);
        return x.square();
    }
    F halftrace()const{
        F x=*this; for(int i=1;i<=n/2;i++)x=x.fr(2)+*this;
        return x;
    }
    std::string hex()const{
        std::string s;char buf[24];
        for(int i=W-1;i>=0;i--){std::snprintf(buf,sizeof buf,"%016llx",(unsigned long long)c[i]);s+=buf;}
        return s.substr(std::min(s.size()-1,s.find_first_not_of('0')));
    }
    static bool valid(){
        for(int p=2;p<n;p++)if(n%p==0){
            F x=F(2).fr(n/p)+2;
            if(x==0)return false;
            // For n=25,35,49 rely on the Python verifier for irreducibility.
            if(x.inv()*x!=1)return false;
        }
        return F(2).fr(n)==2;
    }
};
using P = std::vector<F>;
int deg(const P& p){return int(p.size())-1;}
void trim(P& p){while(!p.empty()&&p.back()==0)p.pop_back();}
P operator+(P a,const P& b){
    if(a.size()<b.size())a.resize(b.size());
    for(int j=0;j<=deg(b);j++)a[j]+=b[j];
    trim(a);return a;
}
P operator*(const P& a,const P& b){
    P c(a.size()+b.size());
    for(int i=0;i<=deg(a);i++)if(a[i]!=0)for(int j=0;j<=deg(b);j++)if(b[j]!=0)c[i+j]+=a[i]*b[j];
    trim(c);return c;
}
P operator*(P a,const F& x){
    for(F& b:a)b=b*x;
    trim(a);return a;
}
P sq(const P& a){
    P b(a.size()*2); for(int j=0;j<=deg(a);j++)b[2*j]=a[j].square();
    trim(b);return b;
}
F eval(const P& a,F x){
    F y=0;for(int j=deg(a);j>=0;j--)y=y*x+a[j];return y;
}
void monic(P& a){
    if(!a.empty()&&a.back()!=1)a=a*a.back().inv();
}
void reduce(P& a,const P& b){
    assert(!b.empty()&&b.back()==1);
    for(int j=deg(a);j>=deg(b);j--)if(a[j]!=0)
        for(int i=0;i<deg(b);i++)if(b[i]!=0)a[j-deg(b)+i]+=a[j]*b[i];
    if(deg(a)>=deg(b))a.resize(deg(b));
    trim(a);
}
P gcd(P a,P b){
    while(!b.empty()){monic(b);reduce(a,b);a.swap(b);}
    monic(a);return a;
}
void split(const P& f,P& roots){
    if(deg(f)<=0)return;
    if(deg(f)==1){roots.push_back(f[0]);return;}
    for(F a=1;;a=a*2){
        P c{0,a},t=c;
        for(int i=1;i<n;i++){t=sq(t)+c;reduce(t,f);}
        P g=gcd(f,t);
        if(deg(g)==0||deg(g)==deg(f))continue;
        split(g,roots);split(gcd(f,t+P{1}),roots);return;
    }
}
P allroots(P f){
    assert(deg(f)>0);
    monic(f);
    P x{0,1},p=x;
    for(int i=0;i<n;i++){p=sq(p);reduce(p,f);}
    P roots;split(gcd(f,p+x),roots);
    return roots;
}
F formula(F t){
    F w=t+t.fr(e),z=t+t.square();
    return (z+w)*(t.square()+t.fr(3*e%n))*z.square().inv();
}
bool attempt(F t,F& u){
    F h=formula(t),h1=h.fr(e),h2=h.fr(2*e%n),f=h.fr((3*e-1)%n);
    P r{0,1},v{1,1},k=sq(r)*h,b=r*v+k;
    P A=b*v*(h1+1), B=b*k+sq(b)*f, C=b*v*sq(v)*h1+k*v*f;
    // w1= (1+h1)w^2+v w+h1 v^2.
    std::array<P,5> w12;
    w12[0]=sq(sq(v)*h1);w12[2]=sq(v);w12[4]=P{(h1+1).square()};
    std::array<P,9> q;
    q[2]=v*sq(v)*h2; q[4]=v*h2;
    for(int i:{0,2,4}){
        q[i]=q[i]+w12[i]*v*h2;
        q[i+1]=q[i+1]+w12[i]*k;
        q[i+2]=q[i+2]+w12[i]*v;
        q[2*i]=q[2*i]+sq(w12[i])*v*(h2+1);
    }
    // Pseudo-reduce q modulo A w^2 + B w + C.
    for(int i=8;i>=2;i--){
        for(int j=0;j<i;j++)q[j]=q[j]*A;
        q[i-1]=q[i-1]+q[i]*B;
        q[i-2]=q[i-2]+q[i]*C;
    }
    const auto &M=q[0], &L=q[1];
    P result=A*sq(M)+B*L*M+C*sq(L);
    F w0=t+t.fr(e),r0=(t+t.square())*w0.inv();
    assert(eval(result,r0)==0);
    if(deg(result)<1)return false;
    for(F a:allroots(result)){
        F l=eval(L,a); if(l==0)continue;
        F w=eval(M,a)*l.inv(); F z=a*w;
        u=z.halftrace();
        if(u!=0&&u!=1&&u!=t&&u!=t+1&&formula(u)==h)return true;
    }
    return false;
}
int main(){
    while(std::cin>>n){
        assert(n>=11&&n<=255&&(n&1)&&n%3);
        for(e=1;4*e%n!=1;e++){}
        W=(n+63)/64;R=n%64;mask=(U(1)<<R)-1;
        for(tail=3;!F::valid();tail+=2){}
        bool found=false;
        for(int i=2;i<1024;i+=2){
            F u,t=i;
            if(attempt(t,u)){
                std::cout<<n<<','<<F(tail).hex()<<','<<t.fr(e-1).hex()<<','<<u.fr(e-1).hex()<<std::endl;
                found=true;break;
            }
        }
        assert(found);
    }
}
