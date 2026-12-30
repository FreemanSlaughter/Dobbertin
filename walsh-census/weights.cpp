// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
#include <bit>
#include <cstdio>
#include <cstdint>
#include <cstdlib>
#include <array>
using U=uint64_t;using V=__uint128_t;
void find(int n,U d){
    U M=(1ull<<n)-1;
    for(int w=2;w<=n/4;w++){
        U z=(1ull<<(w-1))-1;
        while(z<(1ull<<(n-1))){
            U j=2*z+1;
            V p=V(d)*j;
            U y=(U(p)&M)+U(p>>n);
            if(y>=M)y-=M;
            int val=w+std::popcount(M-y);
            if(val<=n/2){
                printf("%d,%lu,%lu,%lu,%d\n",n,d,j,M-y,val);fflush(stdout);
                return;
            }
            U h=z&-z,r=z+h;
            z=r|((r^z)>>(std::countr_zero(h)+2));
        }
    }
    std::abort();
}
int main(){
    puts("n,d,j,minus_dj_mod_M,cost");
    for(U d:{481ul,4572052959ul})find(41,d);
    for(U d:{481ul,2979ul,11810799627ul,73157311967ul})find(45,d);
}
