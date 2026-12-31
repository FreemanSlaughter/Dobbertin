#include <vector>
#include <algorithm>
#include <cstdint>
#include <iostream>
#include <unordered_set>
using U=std::uint64_t;
int main(){
 int n,l;while(std::cin>>n>>l){
 U M=(1ull<<n)-1;
 std::vector<U> E,L(l); for(auto&r:L){std::cin>>r;for(int i=0;i<n;i++)E.push_back((r<<i)%M);}
 std::sort(E.begin(),E.end()); std::unordered_set<U>S(E.begin(),E.end()); std::cout<<n<<' '<<l<<std::endl;
 for(U r:L) {
 int cnt=0;U s[3];
 for(auto it=E.begin();it!=E.end();++it){
 U x=*it;for(auto jt=it+1;jt!=E.end();++jt) {
 U y=*jt,z=3*M-r-x-y;
 if(z>=2*M)z-=2*M;else if(z>=M)z-=M;
 if(z>y && S.find(z)!=S.end()){cnt++;s[0]=x;s[1]=y;s[2]=z;}
 }}
 if(cnt%2) std::cout<<r<<" = "<<cnt<<" last "<<s[0]<<" "<<s[1]<<" "<<s[2]<<std::endl;
 }
 }}
