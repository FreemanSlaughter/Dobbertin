// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// The largest prime exceeds 2^32. Representatives modulo sign fit in 32 bits.
#define CUSTOM_WIDE
#include "wide.cpp"

template<bool D>struct Sixty:Wide<60,3>{
    static constexpr U large=4562284561ULL;
    static constexpr U factors60[]={17,241,61681,large};
    using W=Wide<60,3>;
    Linear linear;
    LinearMap frob;
    void generator(){
        tail=3;
        static_assert(17*241*61681ull*large==N);
        for(c=1;c<q;c++){
            if(trace_power(c,N))continue;
            bool ok=true;
            for(U p:factors60)ok&=trace_power(c,N/p)!=0;
            if(ok)break;
        }
        check(c<q);
    }
    bool hit(U v)const{
        if(!D)return W::hit(v);
        if(v==1)return true;
        U x=v,y=0,z=0,r=0,h=0;
        for(I i=1;i<=4;i++){
            v=linear(v);
            h^=mul(v,r);r^=mul(v,z);z^=mul(v,y);y^=mul(v,x);x^=v;
        }
        U a=mul(x,h),b=mul(x,z);
        U c=1^y^b^mul(mul(x,x),r^a);
        U l=1^y^b^mul(z,z);
        U num=r^a^mul(a,a)^mul(l,c);
        U den=1^mul(mul(x,x),c);
        check(den!=0);
        U u=mul(num,power(den,4094));
        return __builtin_parityll(u&trace_mask)==0;
    }
    unsigned member(Z b)const{
        if(!D)return W::member(b);
        Z one=splat(1),x=b,y=splat(0),z=y,r=y,h=y;
        Z v=b;
        for(I i=1;i<=4;i++){
            v=frob(v);
            if(i==4)h=times(v,r);
            if(i>=3)r^=times(v,z);
            if(i>=2)z^=times(v,y);
            y^=times(v,x);x^=v;
        }
        Z a=times(x,h),w=times(x,z),xx=times(x,x);
        Z c=one^y^w^times(xx,r^a);
        Z l=one^y^w^times(z,z);
        Z num=r^a^times(a,a)^times(l,c);
        Z den=one^times(xx,c);
        check(_mm512_cmpeq_epi64_mask(den,splat(0))==_mm512_cmpeq_epi64_mask(b,one));
        Z d=den;
        for(I i=0;i<10;i++)d=times(times(d,d),den);
        Z value=times(num,times(d,d));
        return _mm512_cmpeq_epi64_mask(_mm512_popcnt_epi64(value&splat(trace_mask))&one,splat(0));
    }

    void configure(I k){
        if(!D){setup(k);test();return;}
        linear.build(*this,12);
        frob.build(linear);
        e=mask/4095-2;
        init_trace();
        U x=813;
        for(I j=0;j<128;j++){
            U a[8];
            for(I i=0;i<8;i++){
                x=x*0x9e3779b97f4a7c15ULL+5;
                a[i]=!j?i:(x>>1)&mask;
            }
            unsigned h=member(load(a));
            for(I i=0;i<8;i++)check(((h>>i)&1)==hit(a[i]));
            check(hit(power(j,e)^power(j^1,e)));
        }
    }
    bool survives(U root,U t,I through)const{
        for(I j=1;j<=through;j+=2){
            U scale=power(trace_power(root,j),mask-e);
            if(hit(mul(scale,trace_power(root,U(V(t)*j%N)))))return false;
        }
        return true;
    }
    void run60(I limit){
        generator();
        if(!D)printf("m=60 tail=3 generator=%lu\n",c);
        for(I i=D?1:3;i<30;i+=2)if(gcd(i,60u)==1){
            configure(i);
            double clock0=clock();
            if(D)printf("Dobbertin");
            else printf("k=%u",i);
            auto a=filter(large,limit,this);
            if(limit){printf(" pilot %u %zu\n",limit,a.size());return;}
            vector<U> v(a.begin(),a.end());
            printf(" %lu/%zu/%zu",large,v.size(),v.size());
            U period=large;
            for(I p:{61681,241,17}){
                U root=trace_power(c,N/p);
                vector<I> r;
                for(I t=1;t<=p/2;t++)
                    if(survives(root,t,min(255u,p/2)))r.push_back(t);
                U inv=1;
                while((period%p)*inv%p!=1)inv++;
                root=trace_power(c,N/(period*p));
                vector<U> out;
                for(U t:v)for(I w:r)for(U z:{w,p-w}){
                    U d=t+period*((z+p-t%p)*inv%p);
                    d=min(d,period*p-d);
                    if(survives(root,d,191))out.push_back(d);
                }
                v=out;period*=p;
                printf(" %u/%zu/%zu",p,r.size(),v.size());
            }
            check(period==N);
            sort(v.begin(),v.end());
            printf(" :");
            for(U z:v)printf(" %lu",z);
            printf("\n");fflush(stdout);
            fprintf(stderr,"m=60 k=%u %0.3f CPU sec\n",i,(clock()-clock0)/CLOCKS_PER_SEC);
            if(D)break;
        }
    }
};
int main(int argc,char**argv){
    I limit=argc>1?atoi(argv[1]):0;
    Sixty<false>().run60(limit);
    Sixty<true>().run60(limit);
}
