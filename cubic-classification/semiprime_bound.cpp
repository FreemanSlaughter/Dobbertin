// g++ -std=c++17 -O3 semiprime_bound.cpp -o semiprime_bound
// ./semiprime_bound [optional-residual.csv]
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

using namespace std;
using Wide = __int128_t;

bool prime(int n) {
    for (int j=2; j*j<=n; ++j) if (n%j==0) return false;
    return n>1;
}
struct Interval {
    Wide lo, hi, denominator, step;
};

// For b = kq, y = c/(pq), cover the whole real interval 0 <= y <= 1.
// The interval for a multiplier l and shift j is
// ((lo+j*step)/denominator, (hi+j*step)/denominator).
// Only l<Q is used, so gcd(l,pq)=gcd(l,p) for every prime q>=Q.
bool covered(int p, int k, int Q) {
    vector<Interval> intervals;
    for (int l=1; l<Q; ++l) {
        int t=gcd(l,p), b=l*k%p;
        if (2*b>p) b-=p;
        for (int variant=0; variant<2; ++variant) {
            int A=(t==1 ? 13 : 18)+variant;
            int C=variant ? 22 : 26;
            int S=5*(p*Q-t*A*l), B=C*t*Q;
            if (abs(b)*B>=S) continue;
            intervals.push_back({max(b,0)*B-S,min(b,0)*B+S,
                                 Wide(p)*B*l,Wide(p)*B});
        }
    }
    Wide a=0,b=1;
    while (a<=b) {
        Wide c=a,d=b;
        for(auto [lo,hi,den,step]: intervals) {
            // Largest shift whose open left endpoint is below a/b.
            Wide j=(a*den-b*lo-1)/(b*step);
            Wide end=j*step+hi;
            if (end*d>c*den) {c=end; d=den;}
        }
        if (a*d==b*c) return false;
        a=c; b=d;
    }
    return true;
}

int threshold(int p,int k) {
    int lo=p,hi=10000;
    if (!covered(p,k,hi)) throw runtime_error("interval cover failed");
    while (hi-lo>1) {
        int m=(lo+hi)/2;
        if (covered(p,k,m)) hi=m;
        else lo=m;
    }
    return hi;
}

// All multipliers satisfying either strict inequality are tested.
bool test(int n,int b,int c) {
    for (int l=1; l*13<n; ++l) {
        int t=gcd(l,n),A=(t==1 ? 13 : 18);
        if (1LL*t*A*l>=n) continue;
        int x=1LL*b*l%n,y=1LL*c*l%n;
        if (x>y) swap(x,y);
        int s=n-max({x,y-x,n-y});
        if (1LL*t*(5*A*l+26*s)<5*n ||
            1LL*t*(5*(A+1)*l+22*s)<5*n) return true;
    }
    return false;
}

// Whether the set is a translate of the two listed families.
bool standard(int n,int b,int c) {
    for (array<int,3> r: {array<int,3>{0,2,3},array<int,3>{0,1,(n-1)/2}}) {
        do {
            if ((r[1]-r[0]+n)%n==b && (r[2]-r[0]+n)%n==c) return true;
        } while (next_permutation(r.begin(),r.end()));
    }
    return false;
}

// 0 means excluded, 1 means distinct, 2 means precisely two coincide.
// All three equal is eliminated by the common-divisor criterion.
// In a repeated pair only a linear power after carrying is excluded.
int restriction(int p,int b,int c) {
    b%=p; c%=p;
    if (b==0) return c!=0 && c!=1 ? 2 : 0;
    if (c==0) return b!=1 ? 2 : 0;
    if (b==c) return b!=p-1 ? 2 : 0;
    if (p==3) return 0;
    if (p==5) return 1;
    return standard(p,b,c) ? 1 : 0;
}

struct Counts {
    long long count=0;
    int maxn=0, b=0, c=0;
    void record(int n,int x,int y) {
        ++count;
        if (n>maxn) {maxn=n;b=x;c=y;}
    }
};

int main(int argc,char **argv) {
    ofstream out;
    if (argc==2) {
        out.open(argv[1]);
        if (!out) throw runtime_error("cannot write table");
        out<<"p,q,n,b,c,repeated_p,repeated_q\n";
    }
    array<Counts,4> total{};
    cout<<"p threshold   repeated neither / p / q / both (count,max-n)\n";
    for (int p=3;p<=59;p+=2) if (prime(p)) {
        array<Counts,4> rows{};
        auto check=[&](int q,int b,int c) {
            int n=p*q;
            int P=restriction(p,b,c),Q=restriction(q,b,c);
            if (!P || !Q || standard(n,b,c)) return;
            if ((b+c)%n==0 || (2*b-c)%n==0 || (2*c-b)%n==0) return;
            if (test(n,b,c)) return;
            int shape=(P-1)+2*(Q-1);
            rows[shape].record(n,b,c); total[shape].record(n,b,c);
            if (out.is_open())
                out<<p<<","<<q<<","<<n<<","<<b<<","<<c<<","<<P-1<<","<<Q-1<<"\n";
        };
        int cutoff=0;
        // A repeated pair modulo q can be anchored at either tied position.
        // The two normalizations have complementary k, so keep only k<p/2.
        for (int k=1;2*k<p;++k) {
            int Q=threshold(p,k); cutoff=max(cutoff,Q);
            for (int q=p+2;q<Q;q+=2) if (prime(q)) {
                int b=k*q;
                for (int r=0;r<p;++r) if (restriction(p,b,r))
                    for (int c=r;c<p*q;c+=p) if (c%q!=0) check(q,b,c);
            }
        }
        // Otherwise the normalization modulo q is unique. The two patterns
        // represent all triples up to translation when q=5 as well.
        // For q>51.6p the old test with l=p or l=2p suffices.
        for (int q=p+2;5*q<=258*p;q+=2) if (prime(q)) {
            for (auto [u,v]:{pair<int,int>{2,3},{1,(q-1)/2}})
                for (int b=u;b<p*q;b+=q)
                    for (int c=v;c<p*q;c+=q) check(q,b,c);
        }
        cout<<p<<" "<<cutoff;
        for(auto &row:rows) cout<<"   "<<row.count<<","<<row.maxn;
        cout<<endl;
    }
    cout<<"Totals and largest uncovered examples (n,b,c)\n";
    for (auto &r:total)
        cout<<r.count<<"   "<<r.maxn<<","<<r.b<<","<<r.c<<"\n";
}
