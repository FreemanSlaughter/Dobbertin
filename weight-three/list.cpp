#include <cstdio>
#include <algorithm>
#include <numeric>
using namespace std;
int main(){
    int n,L,smax[201];
    while(scanf("%d%d",&n,&L)==2){
        for(int i=1;i<=L;i++) if(scanf("%d",&smax[i])!=1) return 1;
        // Place the shortest gap first. Equal gaps are progressions.
        for(int b=1;3*b+3<=n;b++) for(int c=2*b+1;c<n-b;c++){
            if(c-b==n-c) continue;
            if(b==1 && (c==n-2 || c==n/2)) continue;
            bool found=false;
            for(int ell=1;ell<=L;ell++){
                int i=(b*ell)%n,j=(c*ell)%n;
                if(i>j)swap(i,j);
                int s=n-max({i,j-i,n-j});
                if(s<=smax[ell]){found=true;break;}
            }
            if(!found)printf("%d %d %d\n",n,b,c);
        }
    }
}
