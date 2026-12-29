#include <algorithm>
// Find derivative collisions for m - 2^(1/ell) in prime dimension N.
// g++ -std=c++20 -O3 -march=native -DDIM=1693 search.cpp -o search
// ./search 3 3 2871 2 10   (ell, m, modulus tail or 0, first x, trials)
#include "field.hpp"
#ifndef DIM
#define DIM 1693
#endif
using F=Field<DIM>;
using P=std::vector<F>;
using Q=std::vector<P>;
int deg(const P& a) { return int(a.size())-1; }
void trim(P& a){while(a.size()&&a.back()==0)a.pop_back();}
void add(P& a,const P& b,int offset=0){
    if(b.empty())return;
    a.resize(std::max(a.size(),b.size()+offset));
    for(int i=0;i<=deg(b);i++) a[i+offset]+=b[i];
    trim(a);
}
P sq(const P& a){
    P b(2*a.size());
    for(int i=0;i<=deg(a);i++) b[2*i]=a[i].square();
    trim(b); return b;
}
P mul(const P& a,const P& b){
    if(a.empty()||b.empty())return {};
    P c(a.size()+b.size()-1);
    for(int i=0;i<=deg(a);i++) if(a[i]!=0)
        for(int j=0;j<=deg(b);j++) if(b[j]!=0)c[i+j]+=a[i]*b[j];
    trim(c);return c;
}
void monic(P& a){
    if(!a.empty() && a.back()!=1){
        F f=a.back().inv(); for(auto& x:a)x=x*f;
    }
}
void reduce(P& a,const P& b){
    int d=deg(b);
    assert(d>=0 && b.back()==1);
    for(int j=deg(a);j>=d;j--){
        F c=a[j];
        if(c!=0) for(int i=0;i<d;i++)a[j-d+i]+=b[i]*c;
    }
    if(deg(a)>=d)a.resize(d);
    trim(a);
}
P gcd(P a,P b){
    while(!b.empty()){monic(b);reduce(a,b);std::swap(a,b);}
    monic(a);return a;
}
P divide(P a,const P& b) {
    assert(b.size() && b.back()==1);
    int d=deg(b);
    P q(a.size()-b.size()+1);
    for(int j=deg(a);j>=d;j--){
        q[j-d]=a[j]; for(int i=0;i<=d;i++)a[j-d+i]+=q[j-d]*b[i];
    }
    trim(a);assert(a.empty());return q;
}
// Coefficients are polynomials in the original input X. The outer
// indeterminate is the current row variable.
void plus(Q& x,const Q& y,int t=0){
    x.resize(std::max(x.size(),y.size()+t));
    for(int i=0;i<int(y.size());i++)add(x[i+t],y[i]);
}
Q prod(const Q& x,const Q& y){
    Q r(x.size()+y.size());
    for(int i=0;i<int(x.size());i++)if(x[i].size())
        for(int j=0;j<int(y.size());j++)if(y[j].size())
            add(r[i+j],mul(x[i],y[j]));
    return r;
}
Q elimsq(const Q& x){
    Q r(2*x.size());
    for(int i=0;i<int(x.size());i++)r[2*i]=sq(x[i]);
    return r;
}
Q scale(const Q& x,const P& a){
    Q r(x.size()+a.size());
    for(int j=0;j<int(a.size());j++) if(a[j]!=0)
        for(int i=0;i<int(x.size());i++)if(x[i].size())
            add(r[i+j],mul(x[i],P{a[j]}));
    while(r.size()&&r.back().empty())r.pop_back();
    return r;
}
// Reduce R(Y) mod Y^2+cY+d, then take the norm of the residue C+DY.
Q eliminate(const Q& R,int m,F A){
    F u=A.inv();
    P c(m),d(m+1);d[m]=u;
    for(int j=0;j<m;j++)if((j&m)==j)c[j]=u;
    c[0]+=1;
    Q C,D;
    for(int i=int(R.size())-1;i>=0;i--){
        Q Z=scale(D,d);
        plus(C,scale(D,c));
        D.swap(C);C.swap(Z);
        if(C.empty())C.resize(1);
        add(C[0],R[i]);
    }
    Q ans=elimsq(C);
    plus(ans,scale(prod(C,D),c));plus(ans,scale(elimsq(D),d));
    while(ans.size()&&ans.back().empty())ans.pop_back();
    return ans;
}
P constraint(int m,int ell,int e,F A){
    std::vector<F> rows(ell,A);
    for(int i=1;i<ell;i++)rows[i]=rows[i-1].fr(e);
    Q R(m+1);
    R[0]=P{0,0,rows.back(),0,rows.back()};
    for(int i=0;i<m;i++)if((i&m)==i)add(R[i],P{0,0,1});
    R[m]={1};
    for(int i=ell-2;i>=0;i--)R=eliminate(R,m,rows[i]);
    P T; for(int i=0;i<int(R.size());i++)add(T,R[i],i);
    // Translation by one acts simultaneously on all rows.
    assert(!T.empty() && deg(T)%2==0);
    P V(1+deg(T)/2);
    while(T.size()){
        assert(deg(T)%2==0);
        int j=deg(T)/2;F c=T.back();V[j]=c;
        for(int i=0;i<=j;i++)if((i&j)==i)T[i+j]+=c;
        trim(T);
    }
    monic(V);
    return V;
}

// Split a product of distinct linear factors using the binary trace.
void split(const P& p,std::vector<F>& out){
    if(deg(p)<1)return;
    if(deg(p)==1){out.push_back(p[0]);return;}
    if(deg(p)==2){
        F z=p[1]*(p[0]*p[1].inv().square()).halftrace();
        out.push_back(z);out.push_back(z+p[1]);return;
    }
    F c=1;
    for(int j=0;j<DIM;j++,c=c*F(2)){
        P a{0,c},t=a;
        for(int i=1;i<DIM;i++){a=sq(a);reduce(a,p);add(t,a);}
        P b=gcd(p,t);if(deg(b)<1||b==p)continue;
        split(b,out);split(divide(p,b),out);return;
    }
    std::abort();
}
std::vector<F> roots(P p,F input){
    // Only the known pair and the binary pair may be discarded.
    for(F z:{F(0),input.square()+input}){
        P f{z,1};while(deg(p)>=1&&deg(gcd(p,f))==1)p=divide(p,f);
    }
    std::vector<F> out;
    if(deg(p)<1)return out;
    P q{0,1};reduce(q,p);
    for(int i=0;i<DIM;i++){q=sq(q);reduce(q,p);}
    add(q,P{0,1});P g=gcd(q,p);
    std::fprintf(stderr,"  quotient degree %d, rational degree %d\n",deg(p),deg(g));
    split(g,out);return out;
}

int main(int argc,char** argv){
    if(argc!=6){std::fprintf(stderr,"usage: search ell m tail first count\n");return 2;}
    int ell=std::atoi(argv[1]),m=std::atoi(argv[2]),tail=std::atoi(argv[3]);
    int start=std::atoi(argv[4]),count=std::atoi(argv[5]);
    if(!tail) tail=F::find_tail();
    if(!F::valid(tail)||ell<2||ell>=DIM||m<3||m%2==0||start<2)return 2;
    int e=1;while(e<DIM&&(e*ell)%DIM!=1)e++;
    assert(e<DIM);
    auto power=[&](F x){return x.pow(m)*x.fr(e).inv();};
    auto delta=[&](F x){return power(x)+power(x+1);};
    std::fprintf(stderr,"n %d ell %d m %d tail %d e %d\n",DIM,ell,m,tail,e);
    for(int i=0;i<count;i++){
        F x=start+2*i;
        F A=delta(x);if(A==0)continue;
        if(power(x)*(x+1)==power(x+1)*x)continue;
        std::fprintf(stderr,"x = %d\n",start+2*i);
        P p=constraint(m,ell,e,A);
        for(F v:roots(p,x)){
            F y=v.halftrace();
            if(y.square()+y!=v||y==x||y==x+1||y==0||y==1)continue;
            if(delta(y)==A){
                std::printf("%d,%d,%d,%d,%s,%s\n",DIM,ell,m,tail,x.hex().c_str(),y.hex().c_str());
                return 0;
            }
        }
    }
    return 1;
}
