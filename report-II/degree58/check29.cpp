// Independent replay of the base certificates using actual monomial powers.
#include "field.hpp"
#include <array>
#include <cmath>
#include <omp.h>
using namespace std;
constexpr int n=29;
constexpr Z M=(1u<<n)-1;
constexpr int K=40000;
const Field F(n);
const auto known=standard(n);
Z input[K];
Z lower=1,upper=M;
vector<Z> exps;
int bits[n+1]={};

// Enumerate binary necklaces lexicographically, high bit first.
void visit(int pos,int p,Z v){
    if(pos>n){
        if(p!=n||v<lower||v>=upper||gcd(v,M)!=1||known.count(v))return;
        Z w=inverse(v,M);
        for(int r=0;r<n;r++){
            if(w<v)return;
            w=(2*w)%M;
        }
        exps.push_back(v);
        return;
    }
    bits[pos]=bits[pos-p];
    visit(pos+1,p,2*v+bits[pos]);
    if(bits[pos-p]==0){
        bits[pos]=1;
        visit(pos+1,pos,2*v+1);
    }
}
Z derivative(Z x,Z e){
    return F.power(x,e)^F.power(x+1,e);
}
bool valid(Z e,Z cert){
    Z i=cert>>16,j=cert&65535;
    if(i>=K||j>=i)return false;
    Z x=input[i],y=input[j],a=derivative(x,e),b=derivative(y,e);
    for(int k=0;k<n;k++){
        if(a==b)return (x^y)>1;
        x=F.mul(x,x);a=F.mul(a,a);
    }
    return false;
}
int main(int argc,char**argv){
    if(argc==3){lower=atoi(argv[1]);upper=atoi(argv[2]);}
    require(F.primitive()==2,"field");
    for(Z x=2,r=0;r<K;x+=2){
        Z y=x;
        for(int i=1;i<n;i++){
            y=F.mul(y,y);
            if((y&~Z(1))<x)break;
        }
        if((y&~Z(1))>=x)input[r++]=x;
    }
    visit(1,1,0);
    vector<Z> cert(exps.size());
    require(fread(cert.data(),4,exps.size(),stdin)==exps.size(),"missing certificate");
    require(fgetc(stdin)==EOF,"trailing bytes");
    U count=0;
    #pragma omp parallel for reduction(+:count)
    for(size_t i=0;i<exps.size();i++){
        if(!valid(exps[i],cert[i])){
            fprintf(stderr,"invalid certificate at e=%u index=%zu\n",exps[i],i);
            abort();
        }
        count+=(cert[i]>>16)+1;
    }
    printf("n=29 known=%zu checked=%zu total_sample_indices_plus_one=%lu\n",known.size(),exps.size(),count);
}
