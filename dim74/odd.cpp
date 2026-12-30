// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Quadratic lifts from degree 37. Uses the shared projections code.
#define CUSTOM_RUN
#include "../projections/split.cpp"
struct Odd : Field<37>{
    static constexpr I H=5331,J=25781083;
    static_assert(U(H)*J==N);
    vector<I> small(bool inverse, bool reciprocal=false)const{
        F a=trace_power(c,J);
        vector<F> C(H);
        C[1]=a;
        for(I i=2;i<H;i++)C[i]=mul(C[i-1],a)^C[i-2];
        vector<I> v;
        for(I t=3;t<=H/2;t+=3)v.push_back(t);
        for(I j=1;j<=H/2&&v.size();j+=2){
            I count=0;
            for(I t:v){
                F b=C[j*t%H];
                bool found;
                if(reciprocal){
                    // D_{-1}(x)=(x^2+x)^{-1} away from 0,1.
                    b=mul(b,C[j]);
                    found=b==1||(b&&!hit(power(b,mask-1)));
                }else if(inverse){
                    // Test (C_{jt}/C_j^(1/e))^(-e) in I_e.
                    found=b&&hit(mul(C[j],power(b,mask-e)));
                }else{
                    found=hit(mul(b,power(C[j],mask-e)));
                }
                if(!found)v[count++]=t;
            }
            v.resize(count);
        }
        return v;
    }
    void run37(bool quick){
        tail=63;factors={3,1777,J};
        start();init_trace();
        printf("m=37 tail=%u generator=%s\n",tail,decimal(c).c_str());
        gold=true;
        printf("reciprocal=%zu\n",small(false,true).size());
        for(bool g:{true,false}){
            gold=g;
            for(I i=g?1:2;i<=18;i++){
                setup(i);
                if(gold)e=(F(1)<<i)+1;
                validate();
                auto r=small(false),b=small(true);
                printf("%c%u inverse=%zu H=%zu",g?'G':'K',i,b.size(),r.size());
                if(!quick){
                    auto a=screen(J);
                    vector<F> v(a.begin(),a.end());
                    auto z=join(v,J,r,H);
                    sort(z.begin(),z.end());
                    printf(" J=%zu :",a.size());
                    for(F x:z)printf(" %s",decimal(x).c_str());
                }
                printf("\n");fflush(stdout);
            }
        }
    }
};
int main(int argc,char**){
    Odd f;
    f.run37(argc>1);
}
