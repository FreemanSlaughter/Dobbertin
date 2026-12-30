// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Streaming tests in eight parallel field elements.
#define CUSTOM_RUN
#include "lifts.cpp"
#include <ctime>

using Z=__m512i;
inline Z splat(U a){return _mm512_set1_epi64(a);}
inline Z load(const U *p){return _mm512_loadu_si512(p);}
inline void put(U *p,Z x){_mm512_storeu_si512(p,x);}
inline Z transpose(Z x){
    return _mm512_permutexvar_epi8(_mm512_set_epi64(0x3f372f271f170f07,0x3e362e261e160e06,
        0x3d352d251d150d05,0x3c342c241c140c04,0x3b332b231b130b03,
        0x3a322a221a120a02,0x3931292119110901,0x3830282018100800),x);
}
inline Z low_cl(Z a,Z b){
    Z x=_mm512_clmulepi64_epi128(a,b,0x00);
    Z y=_mm512_clmulepi64_epi128(a,b,0x11);
    return _mm512_unpacklo_epi64(x,y);
}
struct Product{
    Z even,odd;
    Product(Z x,Z y):even(_mm512_clmulepi64_epi128(x,y,0x00)),odd(_mm512_clmulepi64_epi128(x,y,0x11)){}
    void add(Product z){even^=z.even;odd^=z.odd;}
};
struct LinearMap{
    Z coeff[8];
    template<class L>void build(const L &f){
        for(int shift=0;shift<8;shift++){
            U mat[8]={};
            for(int i=0;i<8;i++){
                int j=(i+shift)%8;
                for(int b=0;b<8;b++){
                    U x=f(1ull<<(8*j+b));
                    for(int a=0;a<8;a++)mat[i]|=((x>>(8*i+a))&1)<<(8*(7-a)+b);
                }
            }
            coeff[shift]=load(mat);
        }
    }
    Z operator()(Z a)const{
        Z x=transpose(a);
        Z y=_mm512_gf2p8affine_epi64_epi8(x,coeff[0],0);
        #define ROT(i) y^=_mm512_gf2p8affine_epi64_epi8(_mm512_alignr_epi64(x,x,i),coeff[i],0)
        ROT(1);ROT(2);ROT(3);ROT(4);ROT(5);ROT(6);ROT(7);
        #undef ROT
        return transpose(y);
    }
};

template<int m,int f> struct Wide:Field<m>{
    using Base=Field<m>;
    using Base::mask; using Base::N; using Base::c; using Base::e;
    using Base::trace_power; using Base::power; using Base::mul;
    using Base::rounds;
    static_assert(m+bit_width(I(f))<=65 && m>=32 && m<64);
    static Z fold(Product p){
        Z l=_mm512_unpacklo_epi64(p.even,p.odd);
        Z h=_mm512_unpackhi_epi64(p.even,p.odd);
        Z g=splat(f),M=splat(mask);
        Z a=(l&M)^low_cl(_mm512_shrdi_epi64(l,h,m),g);
        return (a&M)^low_cl(_mm512_srli_epi64(a,m),g);
    }
    static Z times(Z a,Z b){return fold(Product(a,b));}

    LinearMap frobenius;
    void setup(){
        this->dob=true;
        this->frob.build(*this,m/5);
        this->e=mask/((1ull<<(m/5))-1)-2;
        this->init_trace();
        frobenius.build(this->frob);
        this->validate();
    }
    unsigned member(Z b)const{
        Z one=splat(1),x=b,y=splat(0),z=y,r=y,h=y;
        auto v=b;
        for(I i=1;i<=4;i++){
            v=frobenius(v);
            if(i==4)h=times(v,r);
            if(i>=3)r^=times(v,z);
            if(i>=2)z^=times(v,y);
            y^=times(v,x);
            x^=v;
        }
        Z a=times(x,h),w=times(x,z),xx=times(x,x);
        Z c=one^y^w^times(xx,r^a);
        Z l=one^y^w^times(z,z);
        Z num=r^a^times(a,a)^times(l,c);
        Z den=one^times(xx,c);
        check(_mm512_cmpeq_epi64_mask(den,splat(0))==_mm512_cmpeq_epi64_mask(b,one));
        // Inversion in the field of 256 elements.
        Z d=den;
        for(I i=0;i<6;i++)d=times(times(d,d),den);
        Z value=times(num,times(d,d));
        Z tr=_mm512_popcnt_epi64(value&splat(this->trace_mask));
        return _mm512_cmpeq_epi64_mask(tr&one,splat(0));
    }

    void test()const{
        U x=23;
        auto step=[&](){x=x*0x9e3779b97f4a7c15ULL+5;return (x>>1)&mask;};
        for(I z=0;z<128;z++){
            U a[8],b[8],u[8],v[8];
            for(I i=0;i<8;i++){
                a[i]=step();b[i]=step();
                if(!z)a[i]=i;
            }
            Z y=load(a);
            put(u,times(y,load(b)));
            unsigned h=member(y);
            for(I i=0;i<8;i++){
                check(u[i]==mul(a[i],b[i]));
                check(((h>>i)&1)==this->hit(a[i]));
            }

            put(v,frobenius(y));
            for(I i=0;i<8;i++) check(v[i]==this->frob(a[i]));
        }
    }
    vector<I> stream(I h,I limit=0)const{
        if(h<10000)return this->screen(h);
        U root=trace_power(c,N/h);
        constexpr I block=4096;
        alignas(64) U prev[block+8],curr[block+8],coef[block+8],pos[block+8],scale[128];
        for(I i=0;i<128;i++)scale[i]=power(trace_power(root,1+2*i),mask-e);
        I p=prime(h);
        if(!limit||limit>h/2)limit=h/2;
        U before=root,next=0;
        vector<I> out;
        for(I start=1;start<=limit;start+=block){
            I n=0;
            for(I i=start;i<=min(start+block-1,limit);i++){
                U a=mul(root,next)^before;
                before=next;next=a;
                if(i%p){
                    pos[n]=i;
                    prev[n]=curr[n]=a;
                    coef[n]=mul(a,a);
                    n++;
                }
            }
            for(I i=0;i<128 && n>=16;i++){
                Z y=splat(scale[i]);
                I count=0;
                for(I j=0;j<n;j+=8){
                    if(j+8>n)for(I o=n;o<j+8;o++)
                        prev[o]=curr[o]=pos[o]=coef[o]=0;
                    Z a=load(prev+j),b=load(curr+j),t=load(pos+j),g=load(coef+j);
                    unsigned keep=255^member(times(y,b));
                    if(j+8>n)keep&=(1u<<(n-j))-1;
                    Z x=times(g,b)^a;
                    _mm512_mask_compressstoreu_epi64(prev+count,keep,b);
                    _mm512_mask_compressstoreu_epi64(curr+count,keep,x);
                    _mm512_mask_compressstoreu_epi64(pos+count,keep,t);
                    _mm512_mask_compressstoreu_epi64(coef+count,keep,g);
                    count+=__builtin_popcount(keep);
                }
                n=count;
                if(n<16){
                    for(I j=0;j<n;j++){
                        U a=prev[j],b=curr[j],g=coef[j];
                        bool ok=true;
                        for(I l=i+1;l<128;l++){
                            if(this->hit(mul(scale[l],b))){ok=false;break;}
                            U z=mul(g,b)^a;a=b;b=z;
                        }
                        if(ok)out.push_back(pos[j]);
                    }
                    n=0;
                }
            }
            for(I j=0;j<n;j++)out.push_back(pos[j]);
        }
        return out;
    }
    void run(vector<I> factors,I limit){
        this->tail=f;
        this->factors=factors;
        this->start();
        printf("m=%d tail=%u generator=%lu\n",m,f,c);

        setup();test();
        printf("D1");
        I h=factors.back();
        auto a=stream(h,limit);
        if(limit){printf(" pilot %u %zu\n",limit,a.size());return;}
        vector<U> v(a.begin(),a.end());
        printf(" %u/%zu/%zu",h,a.size(),v.size());
        U period=h;
        for(auto it=factors.rbegin()+1;it!=factors.rend();it++){
            h=*it;
            auto r=stream(h);
            v=this->join(v,period,r,h);
            period*=h;
            printf(" %u/%zu/%zu",h,r.size(),v.size());
        }
        sort(v.begin(),v.end());
        printf(" :");
        for(U z:v)printf(" %lu",z);
        printf("\n");fflush(stdout);
    }
};
int main(int argc,char**argv){
    check(argc<=2);
    I limit=argc>1?atoi(argv[1]):0;
    Wide<40,57>().run({257,4278255361u},limit);
}
