// Deterministic finite-fiber checks for The arithmetic sign on translation pairs.
// Interpolate a nested resultant over GF(2^15). Differentiate it using square-
// zero variables to recover all coordinates. Only the output is certified.
// The Python verifier substitutes directly over GF(32).
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using F = std::uint16_t;
constexpr int size = 1 << 15, period = size - 1, dim = 7;
F exps[2*period], logs[size], small[32];
int decode[size];
struct Unlucky {};

void require(bool p, const char *message) {
    if (!p) throw std::runtime_error(message);
}
inline F mul(F x, F y) {
    return !x || !y ? 0 : exps[logs[x]+logs[y]];
}
F inv(F x) {
    if (!x) throw Unlucky{};
    return exps[period-logs[x]];
}
F power(F x, int n) {
    if (n == 0) return 1;
    return x ? exps[(logs[x]*n) % period] : 0;
}
void init() {
    int v = 1;
    for (int i = 0; i < period; ++i) {
        require(v && (v!=1 || !i), "primitive polynomial");
        exps[i] = exps[i+period] = v;
        logs[v] = i;
        v <<= 1;
        if (v & size) v ^= size | 3;
    }
    require(v == 1, "field period");
    F root = 0;
    for (int i = 2; i < size; ++i)
        if ((power(i, 5)^power(i, 2)) == 1) { root = i; break; }
    require(root, "GF(32)");
    std::fill(decode, decode+size, -1);
    for (int i = 0; i < 32; ++i) {
        for (int j = 0; j < 5; ++j)
            if ((i >> j)&1) small[i] ^= power(root, j);
        require(decode[small[i]] == -1, "GF(32) basis");
        decode[small[i]] = i;
    }
}

struct Dual {
    std::array<F, dim> c{};
    Dual(F a=0) { c[0] = a; }
    Dual &operator+=(const Dual &y) {
        for (int i=0; i<dim; ++i) c[i] ^= y.c[i];
        return *this;
    }
    friend Dual operator+(Dual x, const Dual &y) { return x+=y; }
    friend Dual operator*(Dual x, F t) {
        for (int i=0; i<dim; ++i) x.c[i] = mul(x.c[i],t);
        return x;
    }
    friend Dual operator*(const Dual &x, const Dual &y) {
        Dual z = x*y.c[0];
        for (int i=1; i<dim; ++i) z.c[i] ^= mul(x.c[0],y.c[i]);
        return z;
    }
};
Dual inverse(Dual x) {
    F y = inv(x.c[0]);
    return x*mul(y,y);
}
Dual power(Dual x, int n) {
    if (!n) return Dual(1);
    if (n & 1) return x*power(x.c[0], n-1);
    return Dual(power(x.c[0], n));
}
using Poly = std::vector<Dual>;
void trim(Poly &p) {
    while (!p.empty() && !p.back().c[0]) {
        for (F x:p.back().c) if (x) throw Unlucky{};
        p.pop_back();
    }
}
Dual resultant(Poly p, Poly q) {
    if (p.size()<q.size()) p.swap(q);
    Dual value(1);
    if (!p.back().c[0] || !q.back().c[0]) throw Unlucky{};
    while (q.size()>1) {
        const int m = int(p.size())-1;
        Dual d=inverse(q.back());
        while (p.size()>=q.size()) {
            Dual a = p.back()*d;
            int start = int(p.size()-q.size());
            for (int j=0; j<int(q.size())-1; ++j) p[j+start] += a*q[j];
            p.pop_back();
        }
        trim(p);
        if (p.empty()) throw Unlucky{};
        value=value*power(q.back(), m+1-int(p.size()));
        p.swap(q);
    }
    return value*power(q[0], int(p.size())-1);
}
template<class Function>
Poly interpolate(int degree, int start, Function at) {
    Poly r;
    std::vector<F> m{1};
    int ns=0;
    for (int i=start; ns<=degree; ++i) {
        if (i>=size || i>start+2*degree+64) throw Unlucky{};
        F x=i;
        Dual y;
        try { y=at(x); } catch (Unlucky &) { continue; }
        Dual t;
        for (int j=ns-1; j>=0; --j) t=t*x+r[j];
        F v=0;
        for (int j=ns; j>=0; --j) v=mul(v,x)^m[j];
        Dual w=(t+y)*inv(v);
        r.resize(ns+1);
        for (int j=0; j<=ns; ++j) r[j]+=w*m[j];
        ++ns;
        m.push_back(0);
        for (int j=ns; j>0; --j) m[j]=mul(m[j],x)^m[j-1];
        m[0]=mul(m[0],x);
    }
    return r;
}

struct Case {
    int A,B,ell,u;
    bool reverse;
    int q() const {return 1<<u;}
    int left() const {return reverse?2*B:A;}
    int right() const {return reverse?A:2*B;}
    int degree() const {
        int x=1,y=1;
        for (int i=0; i<ell; ++i) { x*=left(); y*=right(); }
        return x+q()*y;
    }
    int ordered() const {
        int x=1,y=1,t=1;
        for (int i=0; i<ell; ++i) {
            x*=A; y*=B; t*=B+1;
        }
        if (reverse) return ((1<<ell)-2)*y+2*std::max(0,y-q()*x)+std::max(0,q()*x-t);
        int n=q()*((1<<ell)-2)*y+2*std::max(0,q()*y-x);
        int r=1,d=1,bin=1;
        for (int j=1; j<=ell;++j) {
            r*=A-1;d*=B;bin=bin*(ell+1-j)/j;
            n+=bin*std::max(0,r-q()*d);
        }
        return n;
    }

    // Eliminate the variable in slot one if fixed_left, else in slot zero.
    Poly edge(int index, F val, F c, bool fixed_left) const {
        const bool positive = fixed_left==reverse;
        Poly r(1+(positive?A:2*B));
        if (positive) {
            F y=power(val,B), z=power(val^1,B);
            r[A].c[0] ^= z;
            r[0].c[0] ^= mul(c,mul(y,z));
            for (int i=A;;i=(i-1)&A) {
                r[i].c[0] ^= y;
                if (!i) break;
            }
        } else {
            F y=power(val,A),z=power(val^1,A);
            r[B].c[0] ^= z;
            for (int i=B;;i=(i-1)&B) {
                r[i].c[0] ^= y;
                r[i+B].c[0] ^= c;
                if (!i) break;
            }
        }
        if (index<3 && index+1<ell) {
            r[0].c[2*index+1]=1;
            r[fixed_left?1:0].c[2*index+2]=fixed_left?1:val;
        }
        return r;
    }

    Poly eliminate(const std::vector<F> &c) const {
        return interpolate(degree(), 17, [&](F x) {
            Poly H=edge(0,x,c[0],true);
            if (!H.back().c[0]) throw Unlucky{};
            Poly X=interpolate(right()*right(), 302, [&](F z){
                return resultant(H,edge(1,z,c[1],false));
            });
            F v=power(x,q());
            Poly Y;
            if (ell==3) Y=edge(2,v,c[2],false);
            else {
                Poly K=edge(3,v,c[3],false);
                if (!K.back().c[0]) throw Unlucky{};
                Y=interpolate(left()*left(), 538, [&](F z){
                    return resultant(edge(2,z,c[2],true),K);
                });
            }
            return resultant(X,Y);
        });
    }
};
using Vec=std::vector<F>;

void shrink(Vec &v) {
    while (!v.empty() && !v.back()) v.pop_back();
}
Vec monic(Vec x) {
    shrink(x);
    if (!x.empty()) {
        F y=inv(x.back());
        for (F &z:x) z=mul(z,y);
    }
    return x;
}
Vec divide(Vec &x, const Vec &y) {
    if (y.empty()) throw Unlucky{};
    Vec z(x.size()>=y.size()?x.size()+1-y.size():0);
    F den=inv(y.back());
    while (x.size()>=y.size()) {
        int k=int(x.size()-y.size());
        F f=mul(x.back(),den);
        z[k]=f;
        for (int j=0;j<int(y.size());++j) x[k+j]^=mul(f,y[j]);
        shrink(x);
    }
    return z;
}
Vec quotient(Vec x, const Vec &y) {
    Vec z=divide(x,y);
    require(x.empty(),"inexact division");return z;
}
Vec gcd(Vec x, Vec y) {
    shrink(x); shrink(y);
    while (!y.empty()) {
        divide(x,y);
        x.swap(y);
    }
    return monic(x);
}
void add_product(Vec &x, const Vec &a, const Vec &b) {
    if (a.empty() || b.empty()) return;
    if (x.size()<a.size()+b.size()-1) x.resize(a.size()+b.size()-1);
    for (int i=0;i<int(a.size());++i) if (a[i])
        for (int j=0;j<int(b.size());++j) x[i+j]^=mul(a[i],b[j]);
    shrink(x);
}
Vec ratio(const Vec &P, Vec x, Vec y) {
    Vec a=P, w, v{1};
    shrink(x); shrink(y); divide(x,P); divide(y,P);
    while (!y.empty()) {
        Vec b=divide(a,y);
        add_product(w,b,v);
        a.swap(y);w.swap(v);
    }
    if (a.size()!=1) throw Unlucky{};
    for(F &u:w) u=mul(u,inv(a[0]));
    Vec z; add_product(z,w,x); divide(z,P); return z;
}
Vec invariant(Vec a, int length) {
    Vec out(length);
    while (!a.empty()) {
        if (a.size()%2!=1 || a.size()>2*out.size()-1) throw Unlucky{};
        int j=int(a.size()/2);
        F v=a.back();
        out[j]=v;
        for(int k=j;; k=(k-1)&j) {
            a[j+k]^=v;
            if (!k) break;
        }
        shrink(a);
    }
    return out;
}
Vec column(const Poly &p, int i) {
    Vec z;
    for (auto &x:p) z.push_back(x.c[i]);
    return z;
}
std::string code(const Vec &p) {
    std::string s;
    for (F x:p) {
        if (decode[x]<0) throw Unlucky{};
        s+="0123456789abcdefghijklmnopqrstuv"[decode[x]];
    }
    return s;
}
void certify(Case spec, Vec target) {
    int n=spec.ordered()/2;
    require(spec.ell==int(target.size()),"target length");
    Poly q=spec.eliminate(target);
    Vec p=monic(column(q,0)),d=p;
    for (int i=1;i<int(p.size());++i) d[i-1]=i%2?p[i]:0;
    d.pop_back();
    Vec common=gcd(p,d);
    p=quotient(p,common);
    p=quotient(p,gcd(p,common));
    p=quotient(p,gcd(p,{0,1,1}));
    if (int(p.size())!=2*n+1) {
        std::cerr<<"degree "<<p.size()-1<<" expected "<<2*n<<"\n";
        throw Unlucky{};
    }
    std::string H=code(invariant(p,n+1));
    std::string fields;
    for(int i=0;i<spec.ell-1;++i) {
        Vec y=ratio(p,column(q,2*i+2),column(q,2*i+1));
        if (y.size()<2) y.resize(2);
        y[1]^=1;
        shrink(y);
        fields+=","+code(invariant(y,n));
    }
    if (spec.ell==3) fields+=",";
    std::cout<<(spec.reverse?"reverse":"forward")<<","<<spec.A<<","<<spec.B<<","
             <<spec.ell<<","<<spec.u<<","<<code(target)<<","<<H<<fields<<"\n"<<std::flush;
}
} // namespace

int main() {
    init();
    std::cout<<"order,A,B,ell,u,target,H,X1,X2,X3\n";
    for (Case spec:std::array<Case,10>{{
            {3,3,3,2,true}, {3,3,3,4,true}, {5,3,3,2,false},
            {13,3,3,2,false}, {3,3,4,3,true}, {3,7,3,2,true}, {5,3,3,4,false},
            {13,5,3,2,false}, {21,3,3,2,false}, {25,3,3,2,false}
        }}) {
        std::cerr<<"degree "<<spec.degree()<<" ";
        bool found=false;
        for (int t=0;t<6;++t) {
            try {
                Vec c{small[2+t]};
                if (spec.ell==3) {
                    c.push_back(small[11+t]);
                    c.push_back(small[18+2*t]);
                } else {
                    while (c.size()<4) c.push_back(power(c.back(),4));
                }
                certify(spec,c);
                std::cerr<<" OK "<<t<<"\n";
                found=true; break;
            } catch (Unlucky &) {
                std::cerr<<"retry "<<t<<" ";
            }
        }
        require(found,"no target");
    }
}
