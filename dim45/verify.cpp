// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Independent scalar witness verifier. Compile with assertions.
#ifdef NDEBUG
#error Assertions required
#endif
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <numeric>
#include <vector>
using namespace std;
using U=uint64_t;
using I=uint32_t;
constexpr U M=(U(1)<<45)-1, L=32767, N=M/L;
constexpr I K=23310,W=14*K;
constexpr unsigned Z=65535;
template<int n,U poly> struct Field{
    static U mul(U a,U b){
        U out=0;
        while(b){
            if(b&1)out^=a;
            b>>=1; a<<=1;
            if(a>>n)a^=poly;
        }
        return out;
    }
    static U power(U a,U d){
        if(!d)return 1;
        U h=power(a,d/2);
        U r=mul(h,h);
        return d%2 ? mul(r,a):r;
    }
    static vector<I> classify(){
        constexpr I m=(1<<n)-1;
        // One representative per complementary input pair, in reverse order.
        vector<I> result;
        vector<bool> seen(m+1);
        for(I d=1;d<m;d++){
            if(gcd(d,m)>1)continue;
            fill(seen.begin(),seen.end(),false);
            bool ok=true;
            for(I x=m;x>0;x-=2){
                I b=power(x,d)^power(x-1,d);
                if(seen[b]){ok=false;break;}
                seen[b]=true;
                if(x==1)break;
            }
            if(ok)result.push_back(d);
        }
        return result;
    }
};
using F=Field<45,(1ull<<45)|27>;
U trace(U x){U y=x;for(int i=1;i<=30;i++){x=F::mul(x,x);if(i%15==0)y^=x;}return y;}
U component(I p,I s){
    U t=N/p;
    while(t%p!=s)t+=N/p;
    assert(t<=N);
    return F::power(2,t*L);
}
uint16_t T[73][14][K];
void validate_table(){
    assert(F::power(2,M)==1);
    for(I p:{7,31,73,151,631,23311})assert(F::power(2,M/p)!=1);
    FILE *h=fopen("trace.bin","rb");
    assert(h&&fread(T,sizeof(T),1,h)==1&&fgetc(h)==EOF&&!ferror(h));
    fclose(h);
    array<U,65536> logs{};
    U base=F::power(2,N);
    logs[0]=1;
    for(I i=1;i<L;i++)logs[i]=F::mul(logs[i-1],base);
    // Construct unit vectors for the CRT projections independently.
    U alpha=component(631,1),beta=component(23311,1),gamma=component(73,1);
    vector<U> b(K);b[0]=beta;
    for(I j=1;j<K;j++)b[j]=F::power(b[j-1],3);
    U a=alpha;
    for(I i=0;i<14;i++){
        U y=a;
        for(I u=0;u<73;u++){
            // x -> Tr(y x) is binary linear. Cache it in six 8-bit blocks.
            U block[6][256]{};
            for(I c=0;c<6;c++){
                for(I j=0;j<8&&8*c+j<45;j++)
                    block[c][1<<j]=trace(F::mul(y,1ull<<(8*c+j)));
                for(I j=1;j<256;j++)if(j&(j-1))block[c][j]=block[c][j&(j-1)]^block[c][j&-j];
            }
            for(I j=0;j<K;j++){
                U r=0;
                for(I c=0;c<6;c++)r^=block[c][(b[j]>>(8*c))&255];
                I l=T[u][i][j];assert((l<L||l==Z)&&logs[l]==r);
            }
            y=F::mul(y,gamma);
        }
        a=F::power(a,362);
    }
}
void witness(I row,I e,I c,I pos){
    assert(pos>=1&&pos<=73*W);
    I u=(pos-1)/W,i=((pos-1)/K)%14,j=(pos-1)%K;
    I x=T[u][i][j];
    I y=T[(u*c)%73][(i+row/K)%14][(j+row%K)%K];
    assert(x==Z?y==Z:(U(e)*x)%L==y);
}
int main(){
    static_assert(endian::native==endian::little);
    validate_table();
    auto A=Field<15,32771>::classify();
    auto B=Field<9,529>::classify();
    assert(A.size()==315&&B.size()==117);
    auto first=fopen("first.bin","rb"),extra=fopen("extra.txt","r");
    assert(first&&extra);
    U rows=0,initial=0,other=0,left=0;
    for(I row=0;row<W;row++){
        I opp=(14-row/K)%14*K+(K-row%K)%K;
        if(row>opp)continue;
        rows++;
        for(I e:A){
            I k;assert(fread(&k,sizeof(k),1,first)==1&&k<=W);
            if(k){witness(row,e,0,k);initial++;continue;}
            I count=0;
            for(I t:B)if((e%7)==(t%7)){
                I a,b,c,p;count++;
                assert(fscanf(extra,"%u%u%u%u",&a,&b,&c,&p)==4);
                assert(a==row&&b==e&&c==t%73);
                if(p){witness(a,b,c,p);other++;}
                else{printf("%u %u %u\n",a,b,c);left++;}
            }
            assert(count==39);
        }
    }
    char out;
    assert(fgetc(first)==EOF&&!ferror(first));
    assert(fscanf(extra," %c",&out)==EOF&&!ferror(extra));
    assert(rows==163172&&initial*39+other+left==2004568020ull);
    fprintf(stderr,"rows=%lu initial=%lu grouped=%lu extra=%lu left=%lu total=%lu\n",
            rows,initial,initial*39,other,left,initial*39+other+left);
}
