// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Test the inverse Gold restriction of index 18 in dimension 74.
#define CUSTOM_RUN
#include "../projections/split.cpp"
struct Inverse : Field<37> {
    static constexpr I H=5331, J=25781083;
    static_assert(U(H)*J==N);
    static constexpr U s=(1<<18), E=s+1;
    vector<I> part(I h,I step){
        U a=trace_power(c,N/h);
        vector<U> C(h/2+1);
        C[1]=a;
        for(I i=2;i<=h/2;i++)C[i]=mul(C[i-1],a)^C[i-2];
        vector<U> scale;
        for(I j=1;j<257;j+=2)scale.push_back(C[j]);
        // Batch inversion followed by a linear Frobenius map.
        vector<U> B(h/2+1);
        B[0]=1;
        for(I i=1;i<=h/2;i++)B[i]=mul(B[i-1],C[i]);
        U u=power(B.back(),mask-1);
        Linear f;
        f.build(*this,18);
        for(I i=h/2;i>0;i--){
            U y=mul(u,B[i-1]);
            u=mul(u,C[i]);
            check(mul(C[i],y)==1);
            C[i]=mul(y,f(y));
        }
        check(u==1);
        vector<I> v;
        for(I t=step;t<=h/2;t+=step)v.push_back(t);
        for(I j=1;j<257;j+=2){
            I n=0;
            for(I t:v){
                I z=U(j)*t%h;
                if(!hit(mul(scale[j/2],C[min(z,h-z)])))v[n++]=t;
            }
            v.resize(n);
        }
        printf("h=%u left=%zu\n",h,v.size());
        return v;
    }
    void go(){
        tail=63;factors={3,1777,J};
        start();init_trace();gold=true;
        auto h=part(H,3),j=part(J,1);
        I u=1;
        while(U(u)*J%H!=1)u++;
        for(I a:j)for(I v:h)for(I b:{v,H-v}){
            U t=a+U(J)*((b+H-a%H)*u%H);
            t=min(t,N-t);
            U idx=1;
            for(;idx<1024;idx+=2){
                U y=trace_power(c,idx*t%N);
                if(y&&hit(mul(trace_power(c,idx),power(y,mask-E))))break;
            }
            if(idx>1024)printf("residual %lu\n",t);
        }
    }
};
int main(){Inverse f;f.go();}
