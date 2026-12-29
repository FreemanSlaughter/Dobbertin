// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Integer test and comparison with the projective height census.
#include <algorithm>
#include <array>
#include <string_view>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
using I=std::int64_t;
using std::gcd;
using std::abs;
struct Vec {I x,y;};
I two(I n) {assert(n);return n & -n;}
int test(I a,I b,I c,I d,bool sharp,bool exact=false) {
    I A=a*a-2*b*b, C=c*c-2*d*d, E=a*c-2*b*d, D=a*d-b*c;
    assert(a%2 && c%2 && D && gcd(gcd(A,C),gcd(E,D))==1);
    I h=gcd(a-c,2*(b-d)),h0=gcd(a-c,b-d);
    if (A==E || E==C) return 1;
    if (abs(A+C-2*E)<=h0*h && (!exact || two(E-C)==2 || two(D)==1)) return 1;
    I n[]={(A-E)/h,(E-C)/h,2*D/h};
    assert(n[0]*h==A-E && n[1]*h==E-C && n[2]*h==2*D);
    Vec rows[]={{c,2*d},{-a,-2*b},{d-b,c-a}};
    Vec W={0,0};
    I M=INT64_MAX,k=1;
    for(int i=0;i<3;++i){
        I z=two(n[i]);
        n[i]/=z;
        rows[i].x*=z; rows[i].y*=z;
        W.x+=rows[i].x; W.y+=rows[i].y;
        M=std::min(M,abs(n[i]));
        for(int j=0;j<i;++j) {
            if(sharp) {
                if(abs(n[i])==abs(n[j])||abs(n[j])==1||abs(n[i])==1) return 2;
                continue;
            }
            if(n[i]%n[j]==0 || n[j]%n[i]==0) return 2;
            k=std::max(k,two(n[i]-n[j]));
        }
    }
    if(!exact) for(int S=1;S<8;++S){
        Vec Z={0,0};
        for(int i=0;i<3;++i)if(S>>i&1){Z.x+=rows[i].x;Z.y+=rows[i].y;}
        if (__int128(2)*W.x*Z.x==__int128(W.y)*Z.y) return 3;
    }
    if(sharp){
        if((n[0]>0)!=(n[1]>0)||(n[0]>0)!=(n[2]>0)) return 0;
        for(I &z:n) z=abs(z);
        std::sort(n,n+3);
        I r=(1+two(n[1]-n[0]))/n[0];
        if(!r)return 0;
        for(int i=0;i<3;++i) for(int j=i+1;j<3;++j)
            if(1+two(n[j]-n[i])!=r*n[i])return 0;
        if(exact){
            I common=0;
            for(I z:n){
                I t=r*z-1;
                if(t<2||two(t)!=t)return 0;
                I index=0;
                while(t>1){t/=2;++index;}
                common=gcd(common,index);
            }
            if(common==1)return 0;
        }
        return 4;
    }
    return M>gcd(W.x,W.y)*(1+k)?0:4;
}
bool standard(I a,I b,I c,I d,I bound){
    for(int i=0;i<2;++i){
        auto same=[&](I u,I v){return a==c*u+2*d*v && b==c*v+d*u;};
        if(same(1,3))return true;
        for(I j=1;j<=bound;j*=2) if(same(1,j)||same(1+2*j*j,-j)) return true;
        std::swap(a,c);std::swap(b,d);
    }
    return false;
}
// Disjoint strata of the signed criterion, before additional special cases.
// 0 passes, 1 has a zero, 2-3 repeat rows 1,2, 4-5 repeat row 3,
// 6 repeats all three. In each pair the first bin has common magnitude one.
int stratum(I A,I E,I C,I D,bool pos){
    if(!pos)return 0;
    if(A==E||E==C)return 1;
    I u=(A-E)/two(A-E),v=(E-C)/two(E-C),w=D/two(D);
    if(u==v&&v==w)return 6;
    if(u==v)return 2+(abs(u)>1);
    if(u==w||v==w)return 4+(abs(w)>1);
    return 0;
}
int main(int argc,char**argv){
    bool exact=argc==2 && std::string_view(argv[1])=="--exact";
    bool sharp=exact || (argc==2 && std::string_view(argv[1])=="--sharp");
    bool by_sign=argc==2 && std::string_view(argv[1])=="--signed";
    if(argc!=1&&!sharp&&!by_sign) return 2;
    assert(test(9,-1,-27,71,true)==4);
    assert(test(9,-1,-27,71,true,true)==4);
    assert(test(53,-86,1867,-2807,true,true)==4);
    assert(test(9,-1,-27,71,false)==4);
#ifdef NDEBUG
    return 2;
#endif
    for(I B:{128,256,512,1024}) {
        I counts[2][7]{},standards=0,total=0;
        for (I c=1;c*c<2*B;c+=2)for(I d=-c/2;d<=c/2;d++){
            I C=c*c-2*d*d;
            if(C>B)continue;
            I limit=B*(c+2*abs(d))/C;
            for(I a=-limit;a<=limit;++a) if(a%2)
            for(I b=(a*d-B)/c-1;b*c<=a*d+B;++b) {
                I D=a*d-b*c,E=a*c-2*b*d,A=a*a-2*b*b;
                if(!D||std::max(2*D*D,E*E)>B*B||abs(A)<C)continue;
                if(abs(A)==C&&D*E<=0)continue;
                if(gcd(gcd(A,C),gcd(D,E))!=1) continue;
                int answer=test(a,b,c,d,sharp,exact);
                if(exact && answer) assert(test(a,b,c,d,true)!=0);
                if(sharp && answer) assert(test(a,b,c,d,false)!=0);
                if(standard(a,b,c,d,B)){
                    assert(answer);
                    ++standards;continue;
                }
                bool pos=A>0?a>0:b>0;
                if(by_sign)answer=stratum(A,E,C,D,pos);
                ++counts[pos][answer];
                ++total;
            }
        }
        if(B==1024)assert(standards==16&&total==3523020);
        for(int sign=0;sign<=1;++sign){
            std::printf("%ld,%c",long(B),sign?'+':'-');
            for(int i=0;i<(by_sign?7:5);++i) std::printf(",%ld",long(counts[sign][i]));
            std::puts("");
        }
    }
}
