// Exact ranks for negative Gold powers on prime dimensions, by binary necklaces.
#include "field.hpp"
template<int n,int tail>
struct Test{
    static constexpr Z q=1u<<n,M=q-1,m=n/2;
    Z normal[4][256]={},wbits[35]={},basis[32]={};
    vector<U> bits[5];
    size_t seen=0;
    inline Z mult(Z x,Z y) const{
        U p=clprod(x,y);
        p=(p&M)^clprod(p>>n,tail);
        return Z((p&M)^clprod(p>>n,tail));
    }
    inline Z word(Z x)const{
        return normal[0][x&255]^normal[1][(x>>8)&255]^normal[2][(x>>16)&255]^normal[3][x>>24];
    }
    inline Z rep(Z x)const{
        if(x==0||x==M)return x;
        U w=x|(U(x)<<n);
        Z c=x;
        for(int i=1;c&(c-1);i++){
            Z keep=c&(w>>i);
            if(keep)c=keep;
        }
        return Z(w>>countr_zero(c))&M;
    }
    void visit(Z x){
        Z y=x^mult(x,x),inv=y;
        for(int i=1;i<n-1;i++)inv=mult(y,mult(inv,inv));
        inv=mult(inv,inv);
        require(mult(inv,y)==1,"nonunit");
        Z u=inv,v=y,w=1;
        for(int t=1;t<=4;t++){
            u=mult(u,u);
            w^=v;
            v=mult(v,v);
            if(t<2 || (n>=29 && t<4))continue;
            Z h=rep(word(mult(w,mult(u,inv))));
            require(h&1,"bad output");
            Z j=h>>1;
            bits[t][j>>6]^=U(1)<<(j&63);
        }
        seen++;
    }
    void gen(int pos,int p,Z x,int parity){
        if(pos==n){
            if(p==n && parity==0)visit(x);
            return;
        }
        int b=wbits[pos+1-p];
        wbits[pos+1]=b;
        gen(pos+1,p,x^(b?basis[pos]:0),parity^b);
        if(!b){
            wbits[pos+1]=1;
            gen(pos+1,pos+1,x^basis[pos],parity^1);
        }
    }
    void run(){
        Z u=2;for(int i=0;i<n;i++)u=mult(u,u);
        require(u==2 && (popcount(Z(tail))%2)==0 && (tail&1),"field");
        Z col[32],index[32];
        for(Z b=2;;b++){
            fill(begin(col),end(col),0);Z x=b;int r=0;
            for(int i=0;i<n;i++){
                Z a=x,j=Z(1)<<i;
                while(a){
                    int k=countr_zero(a);
                    if(!col[k]){col[k]=a;index[k]=j;r++;break;}
                    a^=col[k];j^=index[k];
                }
                x=mult(x,x);
            }
            if(r==n){
                Z c=0,s=b;
                for(int i=0;i<n;i++){
                    basis[i]=c;c^=s;s=mult(s,s);
                }
                require(c==1,"trace");
                for(int i=0;i<n;i++){
                    Z v=basis[i];
                    require((mult(v,v)^v)==(b^s),"section");
                    s=mult(s,s);
                }
                break;
            }
        }
        for(int k=0;k<4;k++)for(Z j=0;j<256;j++){
            Z x=(j<<(k*8))&M;
            while(x){int i=countr_zero(x);normal[k][j]^=index[i];x^=col[i];}
        }
        for(int i=n>=29?4:2;i<=4;i++){
            bits[i].resize(size_t(q)/128);
            bits[i].back()=U(1)<<63;
        }
        gen(0,1,0,0);
        require(seen*n==q/2-1,"necklaces");
        for(int i=n>=29?4:2;i<=4;i++){
            U c=0;
            for(U x:bits[i])c+=popcount(x);
            Z singleton=bits[i].back()>>63;
            printf("%d,%d,%lu\n",n,i,singleton+n*(c-singleton));
        }
        fflush(stdout);
        fprintf(stderr,"n=%d, %zu necklaces\n",n,seen);
    }
};
int main(){
    puts("n,i,rank");Test<7,3>().run();
    Test<11,5>().run();Test<13,27>().run();Test<17,9>().run();Test<19,39>().run();
    Test<23,33>().run();Test<29,5>().run();Test<31,9>().run();
}
