// g++ -std=c++17 -O3 gold_bound.cpp -o gold_bound && ./gold_bound
// All arithmetic uses signed 64-bit integers. Largest m tested is 60.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <utility>
using namespace std;
using I = int64_t;
using Range = pair<I,I>;
constexpr int top=14;
static_assert(3*(top+3)+9<=60);
// d is always a power of two. Conversion to unsigned preserves residues.
I residue(I x,I d) { return uint64_t(x) & uint64_t(d-1); }
vector<I> survivors(int l,int m) {
    const I q = I(1)<<m, h = I(1)<<l, step = 2*h;
    const I lo = -h/2, hi = q/2-h/2-1;
    const I lim = min(q/2,8*h);
    vector<I> tests;
    // Front-load a few informative frequencies. Then all odd k < lim.
    for (I k : vector<I>{1,3,5,7,h-1,h+1,2*h-1,2*h+1,2*h+3})
        if (k<lim) tests.push_back(k);
    // Multiplication by an odd constant permutes odd residues modulo lim.
    for (I k=1;k<lim;k+=2) tests.push_back((k*40503)%lim);

    // E_k for r below every threshold is XOR of A(r+j), A(r-j).
    // At threshold t=+j or -j it changes by A(r-t) XOR A(r-t-1).
    // The latter is one exactly when bit l of r-t is zero.
    vector<vector<I>> thresholds;
    for(I k : tests) {
        I a=k;
        vector<I> v;
        for(int i=0;i<m;i++) {
            I j=min(a,q+1-a);
            v.push_back(j); v.push_back(-j);
            a=2*a%(q+1);
        }
        sort(v.begin(), v.end());
        thresholds.push_back(v);
    }
    vector<I> out;
    for (I rho=0;rho<step;rho++) {
        vector<Range> left{{lo,hi}}, next;
        for (auto &v:thresholds) {
            if (left.empty()) break;
            next.clear();
            int e=(m+1)%2;
            for(I t:v) e ^= ((residue(rho-t,step)&(h+1))==0);
            // Scan thresholds and remaining intervals together in ascending order.
            auto it=v.begin();
            auto toggle=[&](I t){e ^= ((residue(rho-t,step)&h)==0);};
            auto retain=[&](I a,I b){
                if(e || a>b) return;
                I start=a+residue(rho-a,step);
                if(start<=b) next.emplace_back(start,b);
            };
            for (auto [a,b]:left) {
                while(it!=v.end() && *it<=a) toggle(*it++);
                while(it!=v.end() && *it<=b) {
                    I t=*it++;
                    retain(a,t-1);
                    toggle(t);
                    a=t;
                }
                retain(a,b);
            }
            left.swap(next);
        }
        for(auto [a,b]:left) {
            for(I r=a;r<=b;r+=step) {
                out.push_back(r);
                assert(out.size()<1000);
            }
        }
    }
    sort(out.begin(),out.end());
    return out;
}
int main(int argc,char **argv) {
    int last=argc==2?stoi(argv[1]):top;
    assert(last<=top);
    for(int l=2;l<=last;l++) {
        I h=I(1)<<l;
        for(int m=2*l+1;m<=3*(l+3)+9;m++) {
            if (!(l%2) && !(m%2)) continue;
            auto v=survivors(l,m);
            vector<I> expected;
            if(l==2) expected={-1,2};
            else if(m%2) expected.push_back(l%2 ? 0 : -1);
            else expected={-h/2,-1,0,(I(1)<<(m-1))-h};
            if (m==2*l+1 && l>=3) {
                I q=I(1)<<m;
                expected.push_back((q+((l%2)?h:-h)-1-3*(h+1))/6);
            }
            if(m==2*l+1 || v!=expected) {
                cout<<"l="<<l<<" m="<<m<<" survivors";
                for(I r:v) cout<<" "<<r;
                cout<<endl;
                if (v!=expected) { cerr << "Unexpected survivor set" << endl; return 1; }
            }
        }
        cout<<"checked l="<<l<<endl;
    }
}
