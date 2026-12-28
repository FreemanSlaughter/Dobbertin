// Search only. Input n tail (decimal) for GF(2^n) = GF(2)[T]/(T^n+tail).
// Output n,tail,x,y (all decimal) for equal unit derivatives of X^(13+2^((n+1)/2)).
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <immintrin.h>
#include <iostream>
#include <string>
#include <vector>

using u64 = std::uint64_t;
using E = __uint128_t;
using Poly = std::vector<E>;    // ascending powers

inline E clmul(u64 x, u64 y) {
    return (E)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x), _mm_cvtsi64_si128(y), 0);
}

std::string decimal(E x) {
    std::string s;
    do {
        s += char('0'+x%10);
        x /= 10;
    } while (x);
    std::reverse(s.begin(),s.end());
    return s;
}

struct Search {
    int n, r;
    u64 tail;
    E mask;
    Search(int n, u64 tail) : n(n), r((n+1)/2), tail(tail), mask((E(1)<<n)-1) {}

    inline E mul(E x, E y) const {
        E lo=clmul(x,y);
        if(n<=64) {
            while(lo>>n) lo=(lo&mask)^clmul(lo>>n,tail);
            return lo;
        }
        E cross=clmul(x,y>>64)^clmul(x>>64,y);
        lo^=cross<<64;
        E hi=clmul(x>>64,y>>64)^(cross>>64);
        for (;;) {
            // Fold the quotient by T^n back into the two low limbs.
            E q=(lo>>n)^(hi<<(128-n));
            if(!q) return lo;
            E t=clmul(q>>64,tail);
            lo=(lo&mask)^clmul(q,tail)^(t<<64);
            hi=t>>64;
        }
    }

    E fr(E x, int k) const {
        while(k--) x=mul(x,x);
        return x;
    }
    E inverse(E x) const {
        assert(x);
        E z=x;
        for(int i=1;i<n-1;i++) z=mul(mul(z,z),x);
        z=mul(z,z);
        assert(mul(x,z)==1);
        return z;
    }
    E power(E x) const {
        E x4=fr(x,2);
        return mul(fr(x,r),mul(x,mul(x4,mul(x4,x4))));
    }
    E delta(E x) const { return power(x)^power(x^1); }

    static void trim(Poly& a) {
        while(!a.empty()&&!a.back()) a.pop_back();
    }
    static void add(Poly& a, const Poly& b, int shift=0) {
        if(a.size()<b.size()+shift) a.resize(b.size()+shift);
        for(int i=0;i<int(b.size());i++) a[i+shift]^=b[i];
        trim(a);
    }
    void scale(Poly& a,E c) const {
        for(auto& x:a) x=mul(x,c);
        trim(a);
    }
    void monic(Poly& a) const {
        if(!a.empty()&&a.back()!=1) scale(a,inverse(a.back()));
    }
    Poly product(const Poly& a,const Poly& b) const {
        Poly z(a.size()+b.size());
        for(int i=0;i<int(a.size());i++) if(a[i])
            for(int j=0;j<int(b.size());j++) if(b[j]) z[i+j]^=mul(a[i],b[j]);
        trim(z);
        return z;
    }
    Poly square(const Poly& a) const {
        Poly z(a.size()*2);
        for(int i=0;i<int(a.size());i++) z[i*2]=mul(a[i],a[i]);
        trim(z);
        return z;
    }
    Poly p13(const Poly& a) const {
        auto b=square(square(a));
        return product(a,product(b,square(b)));
    }
    void reduce(Poly& a,const Poly& b) const {
        assert(!b.empty()&&b.back()==1);
        int d=int(b.size())-1;
        while(int(a.size())>d) {
            E c=a.back();
            a.pop_back();
            if(c) {
                E* p=a.data()+a.size()-d;
                for(int j=0;j<d;j++) if(b[j]) p[j]^=mul(b[j],c);
            }
        }
        trim(a);
    }
    Poly gcd(Poly a,Poly b) const {
        while(!b.empty()) {
            monic(b);
            reduce(a,b);
            a.swap(b);
        }
        monic(a);
        return a;
    }
    static void divide_linear(Poly& a,E x,const Search& s) {
        E v=0;
        for(int j=int(a.size())-1;j>=0;j--) {
            E u=a[j]^s.mul(v,x);
            a[j]=v;
            v=u;
        }
        assert(!v);
        trim(a);
    }
    bool attempt(E x, E& y) const {
        E a=delta(x), b=fr(a,r);
        // h=(Y+1)^13+Y^13, N=a+(Y+1)^13, L=N+h.
        Poly h(13);
        for(int i:{0,1,4,5,8,9,12}) h[i]=1;
        Poly L(14);
        L[0]=a; L[13]=1;
        Poly N=L;
        add(N,h);
        // Phi=L^13+Y^2(L^13+N^13)+b h^13.
        Poly phi=p13(L), t=p13(N), bh=p13(h);
        add(t,phi);
        add(phi,t,2);
        scale(bh,b);
        add(phi,bh);
        assert(phi.size()==171&&phi.back()==1);
        Poly f={0,1};
        for(int i=0;i<r;i++) {
            f=square(f);
            reduce(f,phi);
        }
        f=product(f,h);
        add(f,N);
        auto d=gcd(phi,f);
        divide_linear(d,x,*this);
        divide_linear(d,x^1,*this);
        // Select a quadratic residual factor with roots y and y+1.
        if(d.size()!=3||d[1]!=1) return false;
        y=0;
        for(int j=0;j<r;j++) y=fr(y,2)^d[0];
        return y!=x && (y^1)!=x && delta(y)==a;
    }
};

int main() {
    int n;
    u64 tail;
    while(std::cin>>n>>tail) {
        assert(n>=7 && n<128 && (n&1));
        Search s(n,tail);
        bool ok=false;
        E y;
        for(unsigned x=2;x<4096 && E(x)<=s.mask;x+=2) {
            if(!s.attempt(x,y)) continue;
            std::cout<<n<<','<<tail<<','<<x<<','<<decimal(y)<<std::endl;
            ok=true;
            break;
        }
        if(!ok) std::cerr<<"No witness at n="<<n<<'\n';
    }
}
