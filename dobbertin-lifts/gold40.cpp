// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Specialization of Report II, gold/gold_bound.cpp, with a fixed frequency list.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#include <utility>
#include <numeric>
using namespace std;
using I = int64_t;
using Range = pair<I,I>;
// d is always a power of two. Conversion to unsigned preserves residues.
I residue(I x,I d) { return uint64_t(x) & uint64_t(d-1); }
vector<I> survivors(int l,int m) {
    const I q = I(1)<<m, h = I(1)<<l, step = 2*h;
    const I lo = -h/2, hi = q/2-h/2-1;
    vector<I> tests{1,3,5,7,h-1,h+1,2*h-1,2*h+1,2*h+3};
    for(I k=1;k<128;k+=2) tests.push_back(k);
    if(l>1)for(I t:{h/2,h,2*h,4*h})for(I k=1;k<min(t,I(64));k+=2){tests.push_back(t-k);tests.push_back(t+k);}
    uint64_t u=29;
    for (int j=0;j<8192;j++) {
        u=u*0x9e3779b97f4a7c15ULL+5;
        tests.push_back((u&(8*h-1))|1);
    }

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

int main() {
    constexpr I m=40,N=(I(1)<<m)+1;
    for(int l=1;l<m/2;l+=2)if(gcd(I(l),m)==1){
        I h=I(1)<<l;
        auto v=survivors(l,m);
        vector<I> out;
        for(I r:v) {
            I t=h+1+2*r;
            assert(0<t && t<N);
            out.push_back(min(t,N-t));
        }
        sort(out.begin(),out.end());
        vector<I> expected=l==1 ? vector<I>{1,2,3,7}:vector<I>{1,h-1,h,h+1};
        cout<<"G"<<l<<" :";
        for(auto t:out)cout<<" "<<t;
        cout<<endl;
        if (out!=expected) return 1;
    }
}
