// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Eliminate Kasami lifts by simultaneous projections to subgroups.
#include <immintrin.h>
#include <array>
#include <algorithm>
#include <bit>
#include <cstdlib>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>
#include <string>
using namespace std;
using U=uint64_t;
using V=__uint128_t;
using I=uint32_t;
void check(bool v){if(!v)abort();}
string decimal(V t){
    if(t<10)return string(1,char('0'+t));
    return decimal(t/10)+char('0'+t%10);
}
V cl(U a,U b){
    return V(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
}
I prime(I a){
    for(I p=2;p<=a/p;p++)if(a%p==0)return p;
    return a;
}
template<int m> struct Field{
    using F=conditional_t<(m<64),U,V>;
    static constexpr F q=F(1)<<m, mask=q-1, N=q+1;
    I tail,k;
    F c,e;
    vector<I> factors;
    F mul(F a,F b)const{
        V v=cl(a,b);
        F z,t;
        if constexpr(m<64){
            z=F(v)&mask;t=F(v>>m);
        }else{
            V mid=cl(a,b>>64)^cl(a>>64,b);
            z=(v^(mid<<64))&mask;
            t=(v>>m)^(mid>>(m-64))^(cl(a>>64,b>>64)<<(128-m));
            z^=cl(t>>64,tail)<<64;
        }
        z^=F(cl(t,tail));
        // For m<64 keep all high bits from the first fold.
        if constexpr(m>=60&&m<64){
            V w=V(F(v)&mask)^cl(t,tail);
            return (F(w)&mask)^F(cl(w>>m,tail));
        }
        return (z&mask)^F(cl(z>>m,tail));
    }
    F power(F a,F n)const{
        F v=1;
        while(n){
            if(n&1)v=mul(v,a);
            n>>=1;a=mul(a,a);
        }
        return v;
    }
    F trace_power(F a,F n)const{
        F b=0,d=a;
        for(int j=m;j>=0;j--){
            F x=mul(b,d)^a;
            if(n>>j&1){b=x;d=mul(d,d);}
            else{d=x;b=mul(b,b);}
        }
        return b;
    }
    void start(){
        check(tail<256);
        F prod=1;
        for(I f:factors){
            I p=prime(f),r=f;
            check(p>1&&prod%p);
            while(r%p==0)r/=p;
            check(r==1);prod*=f;
        }
        check(prod==N);
        for(c=1;c<q;c++){
            if(trace_power(c,N))continue;
            bool ok=true;
            for(I f:factors)ok&=trace_power(c,N/prime(f))!=0;
            if(ok)break;
        }
        check(c<q);
    }
    static constexpr int len=(m+7)/8;
    struct Linear {
        F tab[len][256];
        F operator()(F z)const{
            F r=0;
            for(int i=0;i<len;i++)r^=tab[i][(z>>(8*i))&255];
            return r;
        }
        void build(const Field &f,I l){
            for(I i=0;i<len;i++){
                auto row=tab[i];
                row[0]=0;
                for(I b=0;b<8;b++){
                    F t=(F(1)<<(8*i+b))&mask;
                    for(I a=0;a<l;a++)t=f.mul(t,t);
                    for(I j=0;j<(I(1)<<b);j++)row[j+(I(1)<<b)]=row[j]^t;
                }
            }
        }
    };
    static constexpr I rounds=bit_width(unsigned(m))-1;
    Linear dbl[rounds],extra[rounds];
    struct Mat {F a,b,c,d;};
    void setup(I j){
        k=j;
        F s=F(1)<<k;
        e=s*s-s+1;
        I l=1;
        for(I i=0;i<rounds;i++){
            dbl[i].build(*this,(k*l)%m);
            l*=2;
            if((m>>(rounds-1-i))&1){
                extra[i].build(*this,(k*l)%m);
                l++;
            }
        }
        check(l==m);
    }
    bool kasami(F b)const{
        if(b==1)return true;
        F t=b^1;
        Mat y={t,t,1,0};
        for(I i=0;i<rounds;i++){
            auto &f=dbl[i];
            Mat x={f(y.a),f(y.b),f(y.c),f(y.d)};
            y={mul(x.a,y.a)^mul(x.b,y.c),mul(x.a,y.b)^mul(x.b,y.d),
               mul(x.c,y.a)^mul(x.d,y.c),mul(x.c,y.b)^mul(x.d,y.d)};
            if((m>>(rounds-1-i))&1){
                F a=extra[i](t);
                y={mul(a,y.a^y.c),mul(a,y.b^y.d),y.a,y.b};
            }
        }
        check((y.a^y.d)<=1);
        return (y.a==y.d&&(y.a!=1||y.b||y.c))==bool(m%2);
    }
    F trace_mask=0;
    bool gold=false;
    void init_trace(){
        for(I j=0;j<m;j++){
            F x=F(1)<<j,z=x;
            for(I r=1;r<m;r++){x=mul(x,x);z^=x;}
            check(z<=1);
            trace_mask|=z<<j;
        }
    }
    bool hit(F b)const{
        if(!gold)return kasami(b);
        b&=trace_mask;
        return __builtin_parityll(U(b)^U(V(b)>>64))==m%2;
    }
    void validate()const{
        check(hit(0)==!(m%2));
        for(I b=0;b<96;b++)
            check(hit(power(b,e)^power(b^1,e)));
    }
    vector<I> screen(I h)const{
        F a=trace_power(c,N/h);
        vector<F> C(h/2+1);
        C[1]=a;
        for(I i=2;i<=h/2;i++)C[i]=mul(C[i-1],a)^C[i-2];
        vector<I> v;
        v.reserve(h/2);
        I p=prime(h);
        for(I t=1;t<=h/2;t++)if(t%p)v.push_back(t);
        for(I j=1;j<=h/2&&j<257;j+=2){
            F scale=power(C[j],mask-e);
            I count=0;
            for(I t:v){
                I a=U(t)*j%h;
                v[count]=t;
                count+=!hit(mul(scale,C[min(a,h-a)]));
            }
            v.resize(count);
        }
        return v;
    }
    vector<F> join(const vector<F>&v,F period,const vector<I>&r,I h)const{
        U u=1,a=period%h;
        while((u*a)%h!=1)u++;
        vector<F> out;
        F modulus=period*h;
        for(F t:v){
            for(I y:r)for(I z:{y,h-y}){
                F d=t+period*((z+h-U(t%h))*u%h);
                out.push_back(min(d,modulus-d));
            }
        }
        F base=trace_power(c,N/modulus);
        vector<F> sub;
        for(F t:out)sub.push_back(trace_power(base,t));
        // Each column stores C_(jt) by the recurrence on the joined subgroup.
        vector<F> prev=sub,curr=sub,twice;
        for(F a:sub)twice.push_back(mul(a,a));
        for(I i=1;i<193;i+=2){
            F scale=power(trace_power(base,i),mask-e);
            I count=0;
            for(I j=0;j<out.size();j++){
                if(hit(mul(scale,curr[j])))continue;
                F y=mul(twice[j],curr[j])^prev[j];
                out[count]=out[j];prev[count]=curr[j];curr[count]=y;
                twice[count]=twice[j];count++;
            }
            out.resize(count);
        }
        return out;
    }
    void run(bool do_gold){
        gold=do_gold;
        init_trace();
        start();
        printf("m=%d tail=%u generator=%s\n",m,tail,decimal(c).c_str());
        for(I i=gold?1:3;i<m/2;i+=2)if(gcd(i,I(m))==1){
            setup(i);
            if(gold)e=(F(1)<<i)+1;
            validate();
            printf("k=%u",i);
            vector<F> v;
            F period=1;
            for(auto it=factors.rbegin();it!=factors.rend();it++){
                I h=*it;
                auto r=screen(h);
                if(period==1)v.assign(r.begin(),r.end());
                else v=join(v,period,r,h);
                period*=h;
                printf(" %u/%zu/%zu",h,r.size(),v.size());
            }
            sort(v.begin(),v.end());
            printf(" :");
            for(F z:v)printf(" %s",decimal(z).c_str());
            printf("\n");fflush(stdout);
        }
    }
};
#ifndef CUSTOM_RUN
template<int m> void call(int argc,char**argv){
    Field<m> f;
    f.tail=atoi(argv[2]);
    for(int i=3;i<argc;i++)f.factors.push_back(atoi(argv[i]));
    f.run(getenv("GOLD")!=nullptr);
}
int main(int argc,char**argv){
    check(argc>=4);
    switch(atoi(argv[1])){
#define USE(m) case m: call<m>(argc,argv); break;
        USE(32) USE(34) USE(36) USE(38) USE(42) USE(46) USE(48)
        USE(54) USE(62) USE(66) USE(78)
#undef USE
        default:abort();
    }
}
#endif
