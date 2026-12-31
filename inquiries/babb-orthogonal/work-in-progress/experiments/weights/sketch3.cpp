#include <iostream>
#include <array>
#include <vector>
#include <set>
#include <map>
#include <algorithm>
#include <bit>
#include <cstdint>
#include <numeric>
#include <cassert>
using namespace std;
using Z=array<int,8>;
const Z caps{7,7,6,4,7,7,6,4};
const Z slo{0,0,0,0};
int code(Z z) {int res=0;for(int x:z) res=(res<<3)+x;return res;}
Z dec(int x) {Z z;for(int i=7;i>=0;i--){z[i]=x&7;x>>=3;}return z;}
vector<Z> h[4];
int step(int u,Z e){
 Z z=dec(u);
 for(int i=0;i<8;i++) z[i]+=e[i];
 return code({z[1],z[2],z[3],z[0]/2,z[5],z[6],z[7],z[4]/2});
}
vector<int> universe(){
 for(int i:{1,2}) for(Z b:{Z{1,0,1,0},Z{1,0,0,1},Z{0,0,1,1},Z{0,0,0,2}}) {
  if(i==2 && b[3]==2)continue;
  Z z=b;z[7]=i;h[2*z[0]+z[4]].push_back(z);rotate(z.begin(),z.begin()+4,z.end());h[2*z[0]+z[4]].push_back(z);
 }
 vector<int> u;
 for(int v=0;v<(1<<24);v++) {
  Z a=dec(v);bool ok=true;
  for(int i=0;i<8;i++) if(a[i]>caps[i] || a[i]==0) ok=false;
  if(ok)u.push_back(v);
 }
 return u;
}
int main(){
 vector<int> u=universe(),idx(1<<24,-1);
 cerr<<u.size()<<" start\n";
 vector<vector<int>> graph;
 for(int t=1;t<=120;t++){
  vector<int> w;
  for(int j:u) {
   for(auto &e:h[2*((j>>21)&1)+((j>>9)&1)]){
    int p=step(j,e);
    if(idx[p]<t) {w.push_back(p);idx[p]=t;}
   }
  }
  cerr<<t<<": "<<w.size()<<"\n";
  if(w.size()==u.size()) break;
  u.swap(w);
 }
 sort(u.begin(),u.end());
 fill(idx.begin(),idx.end(),-1);
 int n=u.size();for(int i=0;i<n;i++)idx[u[i]]=i;
 graph.resize(n);
 for(int i=0;i<n;i++) {
  int j=u[i];for(auto &e:h[2*((j>>21)&1)+((j>>9)&1)]) {int x=idx[step(j,e)];assert(x>=0);graph[i].push_back(x);}
 }
 constexpr int width=96;
 using row=array<uint64_t,width>;
 vector<row> x(n),y(n);
 uint64_t s=52351;
 for(auto &v:x)for(auto &w:v){s^=s<<8;s^=s>>13;s^=s<<3;w=s*0x94d049bb133111ebULL;}
 for(int t=1;t<=40;t++) {
  for(int i=0;i<n;i++){
   y[i].fill(0);
   for(int j:graph[i])for(int k=0;k<width;k++)y[i][k]^=x[j][k];
  }
  x.swap(y);
  if(t==40){
   int count=0;
   vector<row> basis(64*width);
   for(auto v:x) {
    for(int k=0;k<width;){
     if(!v[k]){k++;continue;}
     int j=k*64+std::countr_zero(v[k]);
     if(basis[j][k]){
       for(int l=k;l<width;l++)v[l]^=basis[j][l];
     }else{basis[j]=v;count++;break;}
    }
    if(count==64*width)break;
   }
   cerr<<"t "<<t<<" rank "<<count<<'\n';
  }
 }
}
