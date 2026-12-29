// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Enumerate exactly the same cubic classes as the higher-order verifier.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main higher_main
#include "../higher/verify.cpp"
#undef main
#pragma GCC diagnostic pop
#include <limits>

using i128=__int128_t;
struct Four {I X,Y,Z,W;};
struct Inputs {I a,b,c,d;}; // (a+b theta+c theta^2)/d, d odd
Four weights(Inputs z){
    i128 a=z.a-z.d,b=z.b,c=z.c;
    auto h=[&](i128 v)->I {
        assert(v>=numeric_limits<I>::min()&&v<=numeric_limits<I>::max());
        return I(v);
    };
    I x=h((b*b-a*c)*z.d),y=h((2*c*c-a*b)*z.d),r=h((a*a-2*b*c)*z.d);
    I w=h(r+a*a*a+2*b*b*b+4*c*c*c-6*a*b*c);
    return {x,y,r,w};
}
I two(I a){
    assert(a!=numeric_limits<I>::min());
    return a ? a & -a : I(1)<<50;
}
I odd(I a){return a/two(a);}

int apply_test(Inputs z,bool *simple=nullptr){
    auto [x,y,r,w]=weights(z);
    assert(z.d%2&&z.a%2);
    if(!x||!y||!r||!w)return 1;
    I v[]={odd(x),odd(y),odd(r),odd(w)};
    sort(v,v+4);
    bool distinct=adjacent_find(v,v+4)==v+4;
    if(simple)*simple=distinct;
    i128 u=two(z.a-z.d),b=two(z.b),c=two(z.c);
    i128 e=min(b,2*c*c),f=min(2*c,2*b*b);
    assert(e<(i128(1)<<49)&&f<(i128(1)<<49));
    i128 k=u<e*f?u:1;
    i128 s,t;
    if(b<2*c*c)s=e*y;
    else if(b>2*c*c){if(w==2*c*y)return 2;s=c*r;}
    else {if(r==2*c*y)return 2;s=c*w;}
    if(c<b*b)t=f*x;
    else if(c>b*b){if(w==2*b*x)return 3;t=b*r;}
    else {if(r==2*b*x)return 3;t=b*w;}
    if(s==k*x)return 4;
    if(t==k*y)return 5;
    return 0;
}
int main(int argc,char **argv){
    if(argc>2)return 2;
    N=3;
    census(8,24);
    assert(pairs_.size()==993908);
    ofstream misses;
    if(argc==2)misses.open(argv[1]);
    I outcomes[6]{},easy=0,fast=0,flip=0;
    for(const auto&row:pairs_){
        auto z=row.v;
        Inputs r{z[0],z[1],z[2],z[3]};
        bool simple=false;
        int code=apply_test(r,&simple);
        assert(!simple||!code);
        if(simple)++easy;
        if(!code&&(r.b%2))++fast;
        auto&p=polys[row.a];auto&q=polys[abs(row.b)-1];
        auto alt=reduced(mult(q.c,p.adj),row.b<0?-p.norm:p.norm);
        if(alt==z)alt=reduced(mult(p.c,q.adj),row.b<0?-q.norm:q.norm);
        assert(alt!=z);
        int other=apply_test({alt[0],alt[1],alt[2],alt[3]});
        assert(code==other);
        if(code&&!other){++flip;code=0;}
        ++outcomes[code];
        if(code&&argc==2)misses<<z[0]<<','<<z[1]<<','<<z[2]<<','<<z[3]<<','<<code<<'\n';
    }
    cout<<"Distinct signed odd parts: "<<easy<<"\n";
    cout<<"Passing with odd linear coefficient: "<<fast<<"\n";
    cout<<"Additional successes from inversion: "<<flip<<"\n";
    for(int i=0;i<6;++i)cout<<i<<" "<<outcomes[i]<<"\n";
    return 0;
}
