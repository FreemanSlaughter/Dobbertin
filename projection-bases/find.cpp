// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Optional search only. The Python checker evaluates all witnesses directly.
#define main bases_main
#include "bases.cpp"
#undef main
template<int m,I tail> struct Search {
    Field<m,tail> f;
    static constexpr I q=1u<<m,M=q-1,N=q+1;
    vector<I> r=vector<I>(N),s=vector<I>(N),param=vector<I>(N);
    Search(){
        I ci=f.power(f.C[1],M-1);
        for(I j=1;j<N;j++)s[j]=f.mul(ci,f.C[j]);
        r[0]=1;
        for(I j=1;j<N;j++){
            r[j]=s[j-1];
            param[j]=f.mul(r[j],f.power(s[j],M-1));
        }
    }
    void run(U d)const{
        I e=d%M;
        vector<I> x(q),y(q);
        for(I j=1;j<N;j++){
            I k=(j*d)%N,z=f.power(s[j],M-e);
            x[param[j]]=f.mul(z,r[k]);
            y[param[j]]=f.mul(z,s[k]);
        }
        vector<U> tags(2*q),witness(2*q);
        for(I u=1;u<=64;u++){
            I inv=f.power(u,M-1),a=f.power(u,e);
            for(I t=0;t<q;t++){
                I v=t^inv;
                if(v<t)continue;
                U key=f.mul(x[t]^x[v],a)|(U(f.mul(y[t]^y[v],a))<<m);
                U i=(key*0x9e3779b97f4a7c15ULL)>>(63-m);
                U w=(U(u)<<m)|f.mul(u,t);
                if(witness[i]&&tags[i]==key){
                    check((w^witness[i])>1);
                    printf("%d %lu %lu %lu\n",m,d,witness[i],w);
                    fflush(stdout);
                    return;
                }
                tags[i]=key;
                witness[i]=w;
            }
        }
        fprintf(stderr,"failed m=%d d=%lu\n",m,d);abort();
    }
};
template<int m,I tail> void search(U d){
    static const Search<m,tail> s;
    s.run(d);
}
int main(){
    int m;U d;
    while(scanf("%d%lu",&m,&d)==2)switch(m){
        case 16: search<16,45>(d);break;
        case 17: search<17,9>(d);break;
        case 18: search<18,39>(d);break;
        case 19: search<19,39>(d);break;
        case 20: search<20,9>(d);break;
        case 21: search<21,5>(d);break;
        default:abort();
    }
}
