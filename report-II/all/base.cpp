#include "field.hpp"
#include <omp.h>

// For each base dimension, check all exponents modulo Frobenius, also
// quotienting by inversion for odd dimensions. Small subfield classification
// is optional. Small fields use the full derivative directly.
void small(int n){
    Field F(n);
    require(n<=16,"too large for small-field check");
    set<I> hits;
    vector<Z> seen(F.q,0);
    Z checked=0;
    for(Z e=1;e<=F.M;e++)if(e==F.M||e==rot(e,n)){
        bool ok=true;checked++;
        for(Z x=0;x<F.q;x+=2){
            Z d=F.power(x,e)^F.power(x+1,e);
            if(seen[d]==e){ok=false;break;}
            seen[d]=e;
        }
        if(ok)hits.insert(e);
    }
    require(hits==standard(n),"small-field classification failed");
    printf("n=%d checked=%u hits=%zu\n",n,checked,hits.size());
}

// If D_e(x) and D_e(y) are conjugate under Frobenius, then D_e(x) = D_e(y^(2^i))
// for some i. Choose inputs in different orbits under squaring and adding 1.
void large(int n){
    double start=omp_get_wtime();
    Field F(n);Z a=F.primitive();Powers P(F,a);
    auto good=standard(n);
    auto subfield=standard(9);
    const Z q=F.q,M=F.M;
    vector<Z> orbit(q);
    Z num=0;
    for(Z x=0;x<q;x++)if(!orbit[x]){
        num++;
        Z z=x;
        do{orbit[z]=num;z=F.mul(z,z);}while(z!=x);
    }
    vector<pair<Z,Z>> samples;
    {
        vector<Z> L(q);
        Z z=1;
        for(Z j=0;j<M;j++){L[z]=j;z=F.mul(z,a);}
        vector<bool> used(num+1);
        for(Z x=2;x<q&&samples.size()<65536;x+=2){
            if(used[orbit[x]]||used[orbit[x+1]])continue;
            used[orbit[x]]=used[orbit[x+1]]=true;
            samples.emplace_back(L[x],L[x+1]);
        }
    }
    printf("base n=%d alpha=%u tail=%u choices=%zu known=%zu\n",n,a,F.p,samples.size(),good.size());fflush(stdout);
    auto representative=[&](Z e){
        Z x=e;
        for(int i=1;i<n;i++){
            x=((x<<1)&M)|(x>>(n-1));
            if(x<e)return false;
        }
        return true;
    };
    size_t checks=0,missed=0;
    U trials=0;
    Z maxtrials=0;
    #pragma omp parallel reduction(+:checks,missed,trials) reduction(max:maxtrials)
    {
        vector<Z> stamp(num+1,0);
        #pragma omp for schedule(dynamic,65536)
        for(Z e=1;e<M;e+=2){
            if(!representative(e))continue;
            if(n==27 && !subfield.count(rot(e,9)))continue;
            if(gcd(e,M)!=1)continue;
            if(rot(inverse(e,M),n)<e)continue;
            if(good.count(e))continue;
            checks++;
            bool excluded=false;
            Z cnt=0;
            for(auto [j,k]:samples){
                Z d=P.scaled(j,e)^P.scaled(k,e);
                Z id=orbit[d];cnt++;
                if(stamp[id]==e){excluded=true;break;}
                stamp[id]=e;
            }
            trials+=cnt;maxtrials=max(maxtrials,cnt);
            if(!excluded){
                missed++;
                fprintf(stderr,"unresolved n=%d e=%u\n",n,e);
            }
        }
    }
    printf("checks=%zu trials=%lu max_trials=%u unresolved=%zu\n",checks,trials,maxtrials,missed);fflush(stdout);
    fprintf(stderr,"n=%d elapsed %.2fs\n",n,omp_get_wtime()-start);
    require(!missed,"missing exclusions");
}
int main(int argc,char**argv){
    for(int i=1;i<argc;i++){
        int n=atoi(argv[i]);
        if(n<=16)small(n);
        else {require(n==23||n==25||n==27,"unexpected dimension");large(n);}
    }
}
