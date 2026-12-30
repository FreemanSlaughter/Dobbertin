// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Streaming tests in eight parallel field elements.
#define CUSTOM_RUN
#include "../projections/split.cpp"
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
    struct Matrix{Z a,b,c,d;};
    static Z fold(Product p){
        Z l=_mm512_unpacklo_epi64(p.even,p.odd);
        Z h=_mm512_unpackhi_epi64(p.even,p.odd);
        Z g=splat(f),M=splat(mask);
        Z a=(l&M)^low_cl(_mm512_shrdi_epi64(l,h,m),g);
        return (a&M)^low_cl(_mm512_srli_epi64(a,m),g);
    }
    static Z times(Z a,Z b){return fold(Product(a,b));}
    static Z dot(Z a,Z b,Z x,Z y){
        Product p(a,x);
        p.add(Product(b,y));
        return fold(p);
    }
    LinearMap dblmap[rounds],extramap[rounds];
    void setup(I k){
        Base::setup(k);
        for(I i=0;i<rounds;i++){
            dblmap[i].build(this->dbl[i]);
            if((m>>(rounds-1-i))&1)extramap[i].build(this->extra[i]);
        }
        this->validate();
    }
    unsigned member(Z b)const{
        Z one=splat(1),zero=splat(0);
        Z t=b^one;
        Matrix y={t,t,one,zero};
        for(I i=0;i<rounds;i++){
            auto &u=dblmap[i];
            Matrix x={u(y.a),u(y.b),u(y.c),u(y.d)};
            y={dot(x.a,x.b,y.a,y.c),dot(x.a,x.b,y.b,y.d),
               dot(x.c,x.d,y.a,y.c),dot(x.c,x.d,y.b,y.d)};
            if((m>>(rounds-1-i))&1){
                Z a=extramap[i](t);
                y={times(a,y.a^y.c),times(a,y.b^y.d),y.a,y.b};
            }
        }
        unsigned h=_mm512_cmpneq_epi64_mask(y.a,y.d);
        check(!_mm512_cmpgt_epu64_mask(y.a^y.d,one));
        return h|_mm512_cmpeq_epi64_mask((y.a^one)|y.b|y.c,zero)|_mm512_cmpeq_epi64_mask(t,zero);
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
            for(I r=0;r<rounds;r++){
                put(v,dblmap[r](y));
                for(I i=0;i<8;i++) check(v[i]==this->dbl[r](a[i]));
            }
        }
    }
    template<class Engine> vector<I> filter(U h,I limit,const Engine *engine)const{
        if(h<10000)return this->screen(h);
        U root=trace_power(c,N/h);
        constexpr I block=4096;
        alignas(64) U prev[block+8],curr[block+8],coef[block+8],pos[block+8],scale[128];
        for(I i=0;i<128;i++)scale[i]=power(trace_power(root,1+2*i),mask-e);
        check(h/2+block<1ull<<32);
        U p=h;for(U k=2;k*k<=h;k++)check(h%k);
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
            for(I i=0;i<128 && n>0;i++){
                Z y=splat(scale[i]);
                I count=0;
                for(I j=0;j<n;j+=8){
                    if(j+8>n)for(I o=n;o<j+8;o++)
                        prev[o]=curr[o]=pos[o]=coef[o]=0;
                    Z a=load(prev+j),b=load(curr+j),t=load(pos+j),g=load(coef+j);
                    unsigned keep=255^engine->member(times(y,b));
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
                            if(engine->hit(mul(scale[l],b))){ok=false;break;}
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
    vector<I> stream(I h,I limit=0)const{return filter(h,limit,this);}
    void run(vector<I> factors,I limit){
        this->tail=f;
        this->factors=factors;
        this->start();
        printf("m=%d tail=%u generator=%lu\n",m,f,c);
        for(I i=3;i<m/2;i+=2)if(gcd(i,I(m))==1){
            setup(i);test();
            I h=factors.back();
            double t=clock();
            printf("k=%u",i);
            auto a=stream(h,limit);
            fprintf(stderr,"m=%d k=%u %0.3f CPU sec\n",m,i,(clock()-t)/CLOCKS_PER_SEC);
            if(limit){printf(" pilot %u %zu\n",limit,a.size());return;}
            vector<U> v(a.begin(),a.end());
            printf(" %u/%zu/%zu",h,a.size(),a.size());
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
    }
};
#ifndef CUSTOM_WIDE
int main(int argc,char**argv){
    check(argc>=2);
    I limit=argc>2?atoi(argv[2]):0;
    switch(atoi(argv[1])){
        case 52:Wide<52,9>().run({17,858001,308761441},limit);break;
        case 58:Wide<58,99>().run({5,107367629,536903681},limit);break;
        case 40:Wide<40,57>().run({257,4278255361u},limit);break;
        case 44:Wide<44,33>().run({17,353,2931542417u},limit);break;
        default:abort();
    }
}
#endif
