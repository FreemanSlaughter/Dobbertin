// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include "field33.hpp"
template<int k,int tail>
set<I> test(const set<I>& base={}){
    constexpr I m=(1<<k)-1;
    vector<I> exp(m),index(m+1),seen(m+1);
    I v=1;
    for(I j=0;j<m;j++){
        exp[j]=v;index[v]=j;
        v=(v<<1)^((v>>(k-1))*((1<<k)+tail));
        check(v!=1||j==m-1);
    }
    check(v==1);
    auto canonical=[](I d){
        I e=d;
        for(int i=1;i<k;i++){
            e=2*e%m;
            d=min(d,e);
        }
        return d;
    };
    set<I> survivors;
    for(I d=1;d<m;d++){
        if(!base.empty()&&!base.contains(d%((1<<(k/2))-1)))continue;
        if(d!=canonical(d))continue;
        bool ok=true;
        seen[1]=d;
        for(I x=2;x<m;x+=2){
            I y=exp[(U(d)*index[x])%m]^exp[(U(d)*index[x+1])%m];
            if(seen[y]==d){ok=false;break;}
            seen[y]=d;
        }
        if(ok)for(I j=0;j<k;j++)survivors.insert((U(d)<<j)%m);
    }
    if(k%2==0){
        set<I> known;
        for(int i=1;i<k;i++)if(gcd(i,k)==1){
            U b=U(1)<<i;
            for(U d:{b+1,(b*b+1-b)%m})for(I j=0;j<k;j++)known.insert((d<<j)%m);
        }
        check(survivors==known);
    }
    printf("dimension %d count %zu rotations",k,survivors.size());
    for(I x:survivors)if(canonical(x)==x)printf(" %u",x);
    printf("\n");
    return survivors;
}
int main(){
    test<6,3>();
    auto base=test<11,5>();
    test<22,3>(base);
}
