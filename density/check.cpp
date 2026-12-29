// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++17 check.cpp -o /tmp/hist && /tmp/hist
// Enumerate all x,x+1 and count the actual histogram, including 0 and 1.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;

struct Field {
  int q, order, modulus;
  vector<int> lg, ex;
  explicit Field(int n):q(1<<n), order(q-1), lg(q), ex(order) {
    // Find and certify a primitive polynomial by a full cycle.
    for (modulus=q+1; modulus<2*q; modulus+=2) {
      int a=1, i=0;
      do {
        ex[i]=a; lg[a]=i++;
        a<<=1;
        if(a>=q) a^=modulus;
      } while(a!=1 && i<order);
      if (i==order && a==1) return;
    }
    std::abort();
  }
  int power(int x,int d) const {
    return x==0 ? 0 : ex[int64_t(lg[x])*d%order];
  }
};

int inverse(int a, int m) {
  int64_t u=1, v=0;
  const int order=m;
  while (m) {
    int z=a/m;
    a-=z*m; swap(a,m);
    u-=z*v; swap(u,v);
  }
  assert(a==1);
  return (u%order+order)%order;
}
void inspect(const Field& f,int n,const char* name,int d,int cap) {
  d=(d%f.order+f.order)%f.order;
  if (!d) d=f.order;
  vector<int> mult(f.q);
  int deleted=0;
  for(int x=0;x<f.q;x+=2) {
    if (!x || f.power(x,d-1)==f.power(x+1,d-1)) {
      ++deleted; continue;
    }
    ++mult[f.power(x,d)^f.power(x+1,d)];
  }
  assert(2*deleted==1+gcd(d-1,f.order));
  int maxreg=*max_element(mult.begin(),mult.end());
  assert(maxreg<=cap);
  for(int x=0;x<f.q;x+=2)
    if(!x || f.power(x,d-1)==f.power(x+1,d-1))
      ++mult[f.power(x,d)^f.power(x+1,d)];
  vector<int> hist(*max_element(mult.begin(),mult.end())+1);
  int W=0, total=0;
  for(int r:mult){ ++hist[r]; W+=r%2; total+=r; }
  assert(2*total==f.q);
  cout<<n<<','<<f.modulus<<','<<name<<','<<d<<','<<deleted<<','<<maxreg<<','<<W<<',';
  for(size_t i=0;i<hist.size();++i) cout<<(i?" ":"")<<hist[i];
  cout<<'\n';
}
int main() {
  cout<<"n,modulus,formula,d,deleted,max_regular,W,counts_from_zero\n";
  for(int n : {7,9,11,13,15,17,19,21,23}) {
    Field f(n);
    int t=1<<((n+1)/2);
    inspect(f,n,"-5",-5,5);
    inspect(f,n,"3+T (ell=2)",3+t,5);
    inspect(f,n,"3+5T (ell=2)",3+5*t,29);
    if(gcd(3+t,f.order)==1)
      inspect(f,n,"(1+3T)/(3+T) (ell=2)",int64_t(1+3*t)*inverse(3+t,f.order)%f.order,f.order);
    if(n%3) {
      int u=1<<inverse(3,n);
      inspect(f,n,"3+3T (ell=3)",3+3*u,37);
    }
  }
}
