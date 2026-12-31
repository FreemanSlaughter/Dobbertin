// Finite witness generator for signed binomials in the square root of Frobenius.
// Compile with a C++20 x86-64 compiler with PCLMULQDQ.  The proof and verifier
// use only the resulting witnesses and do not rely on search completeness.
#include <algorithm>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <immintrin.h>

using F = std::uint64_t;
using Double = __uint128_t;
using Poly = std::vector<F>; // ascending degree
using Pair = std::pair<F, F>;

constexpr int tails[] = {
    3, 5, 3, 3, 5, 27, 3, 9, 39, 5, 33, 9, 39, 5, 9, 75, 5, 63,
    17, 9, 89, 27, 33, 113, 75, 71, 71, 17, 123, 39, 3
};
F betti_bound(int a, int b) {
    F x=std::abs(a)+std::abs(b)-2+2*std::max(-a,0)+2*std::max(-b,0);
    F y=std::abs(a)+2*std::abs(b)-2+2*std::max(-a,0)+4*std::max(-b,0);
    F z=12;
    F bound=(x+1)*(y+1)*(z+1)*(1+x*x+y*y+z*z+x*y+y*z+z*x);
    assert(Double(bound-1)*(bound-1) <= ~F(0));
    return bound;
}

inline Double clmul(F x, F y) {
    return (Double)_mm_clmulepi64_si128(_mm_cvtsi64_si128(x),
                                         _mm_cvtsi64_si128(y), 0);
}

struct Field {
    int n;
    F mask, tail;
    explicit Field(int degree)
        : n(degree), mask((F(1) << n) - 1), tail(tails[(n-3)/2]) {}

    inline F mul(F x, F y) const {
        Double z=clmul(x,y);
        while (z >> n) z=(F(z) & mask) ^ clmul(F(z >> n),tail);
        return F(z);
    }
    F inv(F x) const {
        assert(x);
        F u=x, v=(F(1)<<n)|tail, a=1, b=0;
        while (u!=1) {
            assert(u);
            int s=int(std::bit_width(u))-int(std::bit_width(v));
            if (s<0) {
                std::swap(u,v); std::swap(a,b); s=-s;
            }
            u^=v<<s; a^=b<<s;
        }
        assert(mul(x,a)==1);
        return a;
    }
    F power(F x, F d) const {
        F u=1;
        for (; d; d>>=1) {
            if (d&1) u=mul(u,x);
            x=mul(x,x);
        }
        return u;
    }
    F halftrace(F x) const {
        F y=x;
        for (int i=0; i<(n-1)/2; ++i) {
            y=mul(y,y);
            y=mul(y,y)^x;
        }
        return y;
    }
    static void trim(Poly &f) {
        while (!f.empty() && !f.back()) f.pop_back();
    }
    static int degree(const Poly &f) { return int(f.size())-1; }
    F eval(const Poly &f, F x) const {
        F y=0;
        for (auto i=f.rbegin(); i!=f.rend(); ++i) y=mul(y,x)^*i;
        return y;
    }
    void add(Poly &f, const Poly &g, F c=1, int k=0) const {
        if (!c || g.empty()) return;
        if (f.size()<g.size()+k) f.resize(g.size()+k);
        for (int i=0; i<=degree(g); ++i)
            f[i+k]^=(c==1 ? g[i] : mul(c,g[i]));
        trim(f);
    }
    void monic(Poly &f) const {
        if (!f.empty() && f.back()!=1) {
            F c=inv(f.back());
            for (F &x:f) x=mul(c,x);
        }
    }
    void rem(Poly &f, const Poly &g) const {
        assert(!g.empty());
        int m=degree(g);
        F z=(g.back()==1 ? 1 : inv(g.back()));
        while (degree(f)>=m) {
            int s=degree(f)-m;
            F a=mul(z,f.back());
            f.pop_back();
            for (int j=0; j<m; ++j) f[s+j]^=mul(a,g[j]);
            trim(f);
        }
    }
    Poly gcd(Poly f, Poly g) const {
        while (!g.empty()) {
            rem(f,g);
            f.swap(g);
        }
        monic(f);
        return f;
    }
    Poly sqr(const Poly &f, const Poly &mod) const {
        Poly z(2*f.size());
        for (int i=0; i<=degree(f); ++i) z[2*i]=mul(f[i],f[i]);
        trim(z);
        rem(z,mod);
        return z;
    }
    Poly product(const Poly &f, const Poly &g, const Poly &mod) const {
        Poly z(f.size()+g.size());
        for (int i=0; i<=degree(f); ++i)
            for (int j=0; j<=degree(g); ++j)
                z[i+j]^=mul(f[i],g[j]);
        trim(z);
        rem(z,mod);
        return z;
    }
    // Sylvester resultant with fixed input degrees, even if the leading
    // coefficients vanish at this interpolation point.
    F resultant(Poly f, Poly g) const {
        int a=degree(f), b=degree(g);
        trim(f); trim(g);
        if (f.empty() || g.empty() || (degree(f)<a && degree(g)<b)) return 0;
        F z=mul(power(f.back(),b-degree(g)),power(g.back(),a-degree(f)));
        while (true) {
            if (degree(f)<degree(g)) f.swap(g);
            if (degree(g)==0) return mul(z,power(g[0],degree(f)));
            int m=degree(f);
            rem(f,g);
            if (f.empty()) return 0;
            z=mul(z,power(g.back(),m-degree(f)));
            f.swap(g);
        }
    }
    Poly trace_poly(F c, const Poly &mod) const {
        assert(degree(mod)>1);
        Poly term{0,c}, z=term;
        for (int j=1; j<n; ++j) {
            term=sqr(term,mod);
            add(z,term);
        }
        return z;
    }
    void divide_linear(Poly &f, F root) const {
        F last=0;
        for (auto i=f.rbegin(); i!=f.rend(); ++i) {
            F t=*i^mul(root,last);
            *i=last;
            last=t;
        }
        assert(!last);
        f.pop_back();
    }
};

struct Search : Field {
    int a,b;
    F exponent;
    Search(int a_,int b_,int n_) : Field(n_),a(a_),b(b_),
        exponent(0) {
        __int128 d=(__int128)a+(__int128)b*(F(1)<<((n+1)/2));
        d%=mask;
        if (d<=0) d+=mask;
        exponent=F(d);
    }
    F delta(F x) const { return power(x,exponent)^power(x^1,exponent); }
    Pair small() const {
        std::vector<int> seen(F(1)<<n,-1);
        for (int x=0; x<(1<<n); x+=2) {
            F y=delta(x);
            if (seen[y]!=-1) return {F(seen[y]),F(x)};
            seen[y]=x;
        }
        return {0,0};
    }
    // Numerator after clearing the sign-dependent denominators of
    // Y^i Z^j+(Y+1)^i (Z+1)^j + value, as a polynomial in Z.
    Poly row(F y, int i, int j, F value) const {
        int iy=std::abs(i), jz=std::abs(j);
        F c0=power(y^(i<0),iy), c1=power(y^(i>0),iy);
        if (j<0) std::swap(c0,c1);
        Poly row(j<0 ? 2*jz+1 : jz+1);
        row[jz]=c0;
        for (int k=0; k<=jz; ++k)
            if ((k&jz)==k) row[k]^=c1;
        if (i<0) value=mul(value,power(y^mul(y,y),iy));
        if (j>0) row[0]^=value;
        else {
            for (int k=0; k<=jz; ++k)
                if ((k&jz)==k) row[k+jz]^=value;
        }
        return row;
    }
    Poly resultant_in_T(F alpha, F beta) const {
        // Write T=Y^2+Y.  Translation in Y shifts the eliminated variable
        // by one, so the resultant is a polynomial in T of degree <= D.
        int i=std::abs(a)+std::max(-a,0), j=std::abs(b)+std::max(-b,0);
        int D=(i*i+2*j*j)/2;
        assert(2*D<(1<<std::min(n,30)));
        Poly out, basis{1};
        for (int i=0; i<=D; ++i) {
            F y=2*i, t=mul(y,y)^y;
            Poly f=row(y,a,b,alpha),g=row(y,2*b,a,beta);
            F v=resultant(f,g);
            F coeff=mul(v^eval(out,t),inv(eval(basis,t)));
            add(out,basis,coeff);
            basis.push_back(0);
            for (int j=degree(basis); j>0; --j)
                basis[j]=basis[j-1]^mul(t,basis[j]);
            basis[0]=mul(t,basis[0]);
        }
        monic(out);
        return out;
    }
    Poly equality_in_T(const Poly &mod, F alpha) const {
        // Put T=Y^2+Y and L=Y^sigma+Y. The two numerator summands
        // after clearing the denominators are translations by one.
        int i=std::abs(a), j=std::abs(b);
        std::vector<Poly> P(i+j+1);
        P[1]={1};
        for (int k=2; k<=i+j; ++k) {
            P[k]=P[k-1];
            add(P[k],P[k-2],1,1);
        }
        Poly L, T{0,1};
        for (int k=0;k<(n+1)/2;++k) {
            L=sqr(L,mod);
            add(L,T);
        }
        Poly den{1};
        if (b<0) {
            Poly Z=sqr(L,mod);
            add(Z,L);
            add(Z,T);
            for (int k=j; k; k>>=1) {
                if (k&1) den=product(den,Z,mod);
                if (k>1) Z=sqr(Z,mod);
            }
        }
        Poly out;
        add(out,den,alpha,std::max(-a,0));
        if ((a<0)!=(b<0)) add(L,Poly{1});
        std::vector<std::pair<int,Poly>> powers{{0,Poly{1}}};
        for (int k=1;k<=j;k*=2) {
            if (k&j) {
                int count=powers.size();
                for (int r=0;r<count;++r) {
                    Poly next=product(powers[r].second,L,mod);
                    powers.emplace_back(powers[r].first+k,std::move(next));
                }
            }
            if (2*k<=j) L=sqr(L,mod);
        }
        for (const auto &[k,u]:powers)
            for (int r=0;r<=degree(P[i+j-k]);++r)
                if (P[i+j-k][r]) add(out,u,1,r);
        rem(out,mod);
        return out;
    }
    Pair trial(F x) const {
        F alpha=delta(x), beta=alpha;
        for (int j=0;j<(n+1)/2;++j) beta=mul(beta,beta);
        Poly R=resultant_in_T(alpha,beta);
        F t0=mul(x,x)^x;
        assert(!R.empty() && !eval(R,t0));
        if (degree(R)<2) return {0,0};
        Poly H=equality_in_T(R,alpha);
        Poly G=gcd(R,H);
        assert(!G.empty() && !eval(G,t0));
        while (degree(G)>0 && !eval(G,t0)) divide_linear(G,t0);
        while (degree(G)>0 && !G[0]) divide_linear(G,0);
        if (degree(G)>1) G=gcd(G,trace_poly(1,G));
        // The trace-zero polynomial has simple roots all in F_q.
        for (int j=1;j<n && degree(G)>1;++j) {
            Poly factor=gcd(G,trace_poly(F(1)<<j,G));
            if (degree(factor)>0) G.swap(factor);
        }
        if (degree(G)!=1) return {0,0};
        F y=halftrace(G[0])&~F(1);
        if ((x^y)>1 && delta(y)==alpha) return {x,y};
        return {0,0};
    }
    Pair run() const {
        if (n<=19) return small();
        for (F x=2;x<100;x+=2) {
            auto r=trial(x);
            if (r.first!=r.second) return r;
        }
        throw std::runtime_error("No witness in the chosen trial set");
    }
};

int main() {
    std::cout<<"a,c,n,tail,x,y\n";
    std::cerr<<"a,c,B,N0,witnesses,apn\n";
    std::vector<std::pair<int,int>> examples;
    for (int r=1; r<=13; r+=2)
        for (int m=2; m<=14; m+=2)
            for (int a: {r,-r})
                for (int c: {m,-m}) {
                    if (a==1 && (c==2 || c==4 || c==8)) continue;
                    if (a==9 && c==-2) continue;
                    examples.emplace_back(a,c);
                }
    for (auto [a,b]:examples) {
        F bound=betti_bound(a,b);
        const int limit=std::bit_width((bound-1)*(bound-1));
        assert(limit<=64);
        int witnesses=0;
        std::string positive;
        for (int n=3;n<limit;n+=2) {
            Search test(a,b,n);
            auto [x,y]=test.run();
            if (x==y) {
                if (!positive.empty()) positive+=' ';
                positive+=std::to_string(n);
                continue;
            }
            assert((x^y)>1 && test.delta(x)==test.delta(y));
            std::cout<<a<<','<<b<<','<<n<<','<<test.tail<<','<<x<<','<<y<<'\n';
            ++witnesses;
        }
        std::cerr<<a<<','<<b<<','<<bound<<','<<limit<<','<<witnesses
                 <<','<<positive<<'\n';
    }
}
