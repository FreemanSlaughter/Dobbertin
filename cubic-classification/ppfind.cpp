#include <bits/stdc++.h>
using namespace std;
using ll=long long;
using W=uint64_t;
int modpow(int x,int e,int m){ll b=x,y=1;while(e){if(e&1)y=y*b%m;b=b*b%m;e>>=1;}return y;}
// Each nonconstant basis element is the period P_R[i]. The final lift
// of each orbit is the sum of the other p-1 lifts, stored via Om.
// Products use P_x P_y = sum_{h in H} P_{x+hy}.
struct PeriodField {
 int p,n,M;
 vector<int> H,R,I,Om;
 PeriodField(int p,int n):p(p),n(n),M(p*n),R{n},I(M,-1),Om(M,-1){
  for(int i=1;i<p;i++)H.push_back(modpow(i,n,M));
  sort(H.begin(),H.end());
  assert(set<int>(H.begin(),H.end()).size()==p-1);
  auto hit=[&](int i){return binary_search(H.begin(),H.end(),modpow(2,i,M));};
  assert(hit(n)&&!hit(n/p));
  for(int i=n;i<M;i+=n)I[i]=0;
  for(int i=1;i<n;i++)if(I[i]<0&&Om[i]<0){
    int idx=R.size();
    for(int j=0;j<p;j++){
      int r=i+n*j;
      if(j!=p-1)R.push_back(r);
      for(int h:H){
        int z=ll(r)*h%M;
        if(j==p-1)Om[z]=idx;else I[z]=idx+j;
      }
    }
  }
  assert(int(R.size())==n);
 }
 template<typename Op> inline void add(int x,Op op) const {
   if(I[x]>=0)op(I[x]);else if(x)for(int i=0;i<p-1;i++)op(Om[x]+i);
 }
 template<typename Op> inline void prod(int x,int y,Op op)const{
   for(int h:H)add((ll(x)+ll(h)*y)%M,op);
 }
};
// Eliminate over GF(2) in panels, with a table of all combinations
// of the pivot rows of one panel. The last column is the RHS.
struct Matrix {
 int n,M,k;
 vector<W> aa,lookup;
 vector<W*> rows;
 vector<int> piv;
 Matrix(int n):n(n),M((n+256)/256*4),k(n>6000?8:6),aa(n*M),lookup((1<<k)*M),rows(n){
   for(int i=0;i<n;i++)rows[i]=aa.data()+M*i;
 }
 inline void bit(int i,int j){rows[i][j/64]^=W(1)<<(j%64);}
 inline static bool get(W* a,int j){return a[j/64]>>(j%64)&1;}
 inline void sum(W* __restrict a,W* __restrict b,int j){for(int w=j;w<M;w++)a[w]^=b[w];}
 inline void blend(W* __restrict a,W* __restrict b,W* __restrict c,int j){for(int w=j;w<M;w++)a[w]=b[w]^c[w];}

 bool solve(vector<W>&out){
  int rank=0;
  for(int l=0;l<n;){
    int end=min({l+k,(l/64+1)*64,n}),j=l/64,w=l%64;
    W mask=(W(1)<<(end-l))-1;
    int base=rank;
    int maps[256]={};
    int scan=rank;
    while(scan<n&&rank-base<end-l){
       W* row=rows[scan];
       int pat=(row[j]>>w)&mask;
       int cmp=maps[pat];
       if(cmp){
         for(int b=base;b<rank;b++)if(get(row,piv[b]))sum(row,rows[b],j);
         pat=(row[j]>>w)&mask;
       }
       if(!pat){scan++;continue;}
       int pv=__builtin_ctz(pat);
       piv.push_back(l+pv);
       swap(rows[rank],rows[scan]);
       int bit=1<<(rank-base);
       for(int a=0;a<int(1<<(end-l));a++){
          if(a>>pv&1)maps[a]|=bit;
       }
       rank++;scan++;
    }
    // Re-reduce the selected rows into a local identity across pivot positions.
    for(int a=rank-1;a>=base;a--)for(int b=base;b<a;b++)
      if(get(rows[b],piv[a]))sum(rows[b],rows[a],j);
    int S=1<<(rank-base);
    for(int i=1;i<S;i++)blend(&lookup[M*i],&lookup[M*(i&(i-1))],rows[base+__builtin_ctz(i)],j);
    for(int a=scan;a<n;a++){
      W* row=rows[a];
      int u=maps[(row[j]>>w)&mask];
      if(u)sum(row,&lookup[M*u],j);
    }
    l=end;
  }
  for(int i=rank;i<n;i++)if(get(rows[i],n))return false;
  out.assign(M,0);out[n/64]=W(1)<<(n%64);
  for(int i=rank-1;i>=0;i--){
    W v=0;
    for(int j=piv[i]/64;j<M;j++)v^=rows[i][j]&out[j];
    if(__builtin_parityll(v))out[piv[i]/64]^=W(1)<<(piv[i]%64);
  }
  out[n/64]^=W(1)<<(n%64);
  return true;
 }
};

int main(){
 int p,n,b,c;
 while(cin>>p>>n>>b>>c){
   PeriodField F(p,n);
   int V=F.M;
   int a=modpow(2,b,V),d=modpow(2,c,V);
   mt19937 gen(99);
   auto fro=[&](int x,int t){return int(ll(x)*t%V);};
   auto start=clock();
   for(int attempt=0;attempt<128;attempt++){
      Matrix A(n);vector<W> out;
      vector<int> sel={1}; if(attempt)sel.push_back(2+gen()%(n-2));
      auto target=[&](int i){A.bit(i,n);};
      for(int j:sel){
        int u=F.R[j],v=fro(u,a),w=fro(u,d);
        F.add(u,target);F.add(v,target);F.add(w,target);
        for(int k:sel){
           int y=F.R[k];
           F.prod(u,fro(y,a),target);F.prod(u,fro(y,d),target);F.prod(v,fro(y,d),target);
        }
        for(int k=1;k<n;k++){
           int y=F.R[k],z=fro(y,a),t=fro(y,d);
           auto column=[&](int i){A.bit(i,k);};
           F.prod(u,z,column);F.prod(u,t,column);
           F.prod(v,y,column);F.prod(v,t,column);
           F.prod(w,y,column);F.prod(w,z,column);
        }
      }
      if(A.solve(out)){
        printf("%d,%d,%d,%d,%d,",p,n,b,c,attempt?sel[1]:0);
        for(int j=(n-1)/64;j>=0;j--)printf("%016lx",out[j]);
        puts("");fflush(stdout);
        cerr<<p<<" "<<n<<" "<<b<<" "<<c<<" trial "<<attempt<<" took "<<(clock()-start)*1./CLOCKS_PER_SEC<<"\n";
        break;
      }
      assert(attempt<127);
   }
 }
}

