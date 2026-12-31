// Recover binary derivative collisions without enumerating the large fields.
// NTL is used only for generation. The verifier uses integer masks.
#include <NTL/GF2EXFactoring.h>
#include <NTL/GF2XFactoring.h>
#include <NTL/ZZ.h>

#include <algorithm>
#include <cassert>
#include <iostream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <vector>
using namespace NTL;
using namespace std;
using Pol = GF2EX;
using Bivar = vector<Pol>;  // Indexed by the independent boundary variable.

static GF2E element(unsigned long k) {
    GF2X a;
    for (int b = 0; k; ++b, k >>= 1) if (k & 1) SetCoeff(a, b);
    return to_GF2E(a);
}
static ZZ digits(const GF2X &a) {
    ZZ k(0);
    for (long i = deg(a); i >= 0; --i) k = 2*k + IsOne(coeff(a, i));
    return k;
}
static ZZ digits(const GF2E &a) { return digits(rep(a)); }
static Pol mon(long k) { Pol p; SetCoeff(p,k,1); return p; }
static GF2E frob(GF2E c,int s) {
    for (int k = 0; k < s; ++k) sqr(c,c);
    return c;
}

// Eliminate Y using Y^2 = R(Z) Y + S(Z), where
// c R = Z^2+Z+1+c and c S = Z^3. The norm of A+B Y
// is A^2 + R AB + S B^2. Coefficients in the boundary variable
// are kept separately until the last substitution.
static Bivar descend(const Bivar &v,const GF2E &c) {
    GF2E ic=inv(c);
    Pol R=(mon(2)+mon(1)+1)*ic+1;
    Pol S=mon(3)*ic;
    const auto n=v.size();
    Bivar a(n),b(n),ans(2*n-1);
    for (size_t t=0;t<n;++t) {
        for (long j=deg(v[t]);j>=0;--j) {
            Pol tmp=b[t]*S+coeff(v[t],j);
            b[t]=a[t]+R*b[t];
            swap(a[t],tmp);
        }
        ans[2*t]=sqr(a[t])+S*sqr(b[t]);
    }
    for (size_t i=0;i<n;++i) for (size_t j=0;j<n;++j)
        ans[i+j] += R*(a[i]*b[j]);
    return ans;
}
static Pol elimination(int m,int s,int ell,int u,bool reverse,const GF2E &c) {
    const int q=1<<u;
    Bivar p(3);
    int scale=reverse?q:1;
    // At the last row the boundary is z = X^q in the forward
    // direction, and z = X in the reverse direction.
    GF2E b=frob(c,((ell-1)*s+(reverse?u:0))%m);
    p[0]=mon(3*scale);
    p[1]=mon(2*scale)+mon(scale)+1+b;
    p[2]=mon(0)*b;
    for (int i=ell-2;i>=0;--i) {
        b=frob(c,i*s%m);
        p=descend(p,b);
    }
    Pol res;
    for (size_t i=0;i<p.size();++i) res += p[i] << (i*(reverse?1:q));
    if (deg(res)<1) throw runtime_error("degenerate target");
    MakeMonic(res);
    return res;
}
static void record(int r,int m,int s,const GF2X &f,const ZZ &x,const ZZ &y) {
    cout<<r<<','<<m<<','<<s<<','<<digits(f)<<','<<x<<','<<y<<'\n'<<flush;
}
static void solve(int m,int s) {
    GF2X f;BuildSparseIrred(f,m);GF2E::init(f);
    int h=m/3;
    const bool rev=s==h-1 || s==2*h-1;
    int ell=(2*s==h+1 || 2*s==5*h+1)?6:3;
    int u=rev?3:ell==3?6:3;
    assert((ell*(rev?m-s:s))%m==u);
    for (int trial=2;trial<1000;trial++) {
        GF2E c=element(trial);
        Pol res=elimination(m,s,ell,u,rev,c);
        GF2EXModulus F(res);
        Pol part=GCD(res,PowerXMod(power2_ZZ(m),F)+mon(1));
        if (deg(part)<4) continue;
        vector<ZZ> hits;
        for (const GF2E &z: FindRoots(part)) {
            if(IsZero(z)||IsOne(z)) continue;
            GF2E y=frob(z,s);
            if (z*sqr(z)+(sqr(z)+z+1)*y!=c*y*(y+1)) continue;
            ZZ a=digits(z);
            if(!IsOdd(a)) hits.push_back(a);
        }
        if(hits.size()>=2) {
            sort(hits.begin(),hits.end());
            record(0,m,s,f,hits[0],hits[1]);
            return;
        }
    }
    throw runtime_error("no collision in trial range");
}
static void small(int r,int m,int s) {
    const int n=max(1,r)*m;
    GF2X f;BuildSparseIrred(f,n);GF2E::init(f);
    ZZ d=r==0?to_ZZ(3):(power2_ZZ(n)-1)/(power2_ZZ(m)-1);
    d -= power2_ZZ(s);
    if (d<=0) d+=power2_ZZ(n)-1;
    unordered_map<long,long> table;
    for(long j=0;j<(1L<<n);j+=2) {
        GF2E z=element(j);
        long v=conv<long>(digits(power(z,d)+power(z+1,d)));
        if (auto [it,ok]=table.try_emplace(v,j);!ok) {
            record(r,m,s,f,to_ZZ(it->second),to_ZZ(j));
            return;
        }
    }
    throw runtime_error("no direct collision");
}
int main(int argc,char **argv) {
    SetSeed(to_ZZ(42));
    if (argc==3) {
        solve(stoi(argv[1]),stoi(argv[2]));
        return 0;
    }
    cout<<"r,m,s,modulus,x,y\n";
    for(int s=0;s<9;++s)
        if(s!=2 && s!=5 && s!=8) small(0,9,s);
    for(int h:{9,27,81})
        for(int s:{h+2,2*h+2,h-1,2*h-1,(h+1)/2,(5*h+1)/2}) {
            if(h==9) small(0,3*h,s);
            else if(h==27 || 2*s==h+1 || 2*s==5*h+1) solve(3*h,s);
        }
    for(int r:{7,11,19}) for(int s:{0,1}) small(r,2,s);
}
