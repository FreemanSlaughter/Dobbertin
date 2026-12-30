// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Two limbs per element for the extension from degree 74 to degree 148.
#define CUSTOM_WIDE
#include "wide.cpp"
struct Pair {
    Z lo,hi;
    Pair operator^(const Pair &b)const{return {lo^b.lo,hi^b.hi};}
    static Pair constant(V a){return {splat(U(a)),splat(U(a>>64))};}
    unsigned zero()const{return _mm512_cmpeq_epi64_mask(lo|hi,splat(0));}
};

struct Frobenius {
    LinearMap ll,lh,hl,hh;
    template<class L>void build(const L &f){
        ll.build([&](U a){return U(f(a));});
        lh.build([&](U a){return U(f(a)>>64);});
        hl.build([&](U a){return U(f(V(a)<<64));});
        hh.build([&](U a){return U(f(V(a)<<64)>>64);});
    }
    Pair operator()(Pair x)const{
        return {ll(x.lo)^hl(x.hi),lh(x.lo)^hh(x.hi)};
    }
};
struct LongProduct{
    Product x,y,z;
    LongProduct(Pair a,Pair b):x(a.lo,b.lo),y(a.lo,b.hi),z(a.hi,b.hi){
        y.add(Product(a.hi,b.lo));
    }
    void add(LongProduct p){x.add(p.x);y.add(p.y);z.add(p.z);}
    static Pair unpack(Product p){
        return {_mm512_unpacklo_epi64(p.even,p.odd),_mm512_unpackhi_epi64(p.even,p.odd)};
    }
    Pair reduce()const{
        Pair a=unpack(x),b=unpack(y),c=unpack(z);
        Z low=a.lo,mid=a.hi^b.lo,high=b.hi^c.lo;
        Z f=splat(71),bits=splat(1023);
        // Reduce X^74 to X^6+X^2+X+1, first on the entire high part,
        // then on at most five remaining high bits.
        Pair w=unpack(Product(_mm512_shrdi_epi64(mid,high,10),f));
        Z h=w.hi^low_cl(_mm512_srli_epi64(high,10),f);
        return {low^w.lo^low_cl(_mm512_srli_epi64(h,10),f),(mid^h)&bits};
    }
};
inline Pair times(Pair a,Pair b){return LongProduct(a,b).reduce();}
inline Pair dot(Pair a,Pair b,Pair x,Pair y){
    LongProduct p(a,x);p.add(LongProduct(b,y));return p.reduce();
}
struct Column {
    static constexpr I size=4096;
    alignas(64) U a[size+8]={},b[size+8]={};
    void set(I i,V v){a[i]=v;b[i]=v>>64;}
    V get(I i)const{return a[i]^(V(b[i])<<64);}
    Pair read(I i)const{return {load(a+i),load(b+i)};}
    void put_kept(I i,I keep,Pair v){
        _mm512_mask_compressstoreu_epi64(a+i,keep,v.lo);
        _mm512_mask_compressstoreu_epi64(b+i,keep,v.hi);
    }
};
struct Degree74:Field<74>{
    static constexpr int m=74;
    struct Matrix{Pair a,b,c,d;};
    Frobenius dm[rounds],em[rounds];
    unsigned member(Pair b)const{
        Pair one=Pair::constant(1),zero=Pair::constant(0),t=b^one;
        Matrix y={t,t,one,zero};
        for(I i=0;i<rounds;i++){
            auto &u=dm[i];
            Matrix x={u(y.a),u(y.b),u(y.c),u(y.d)};
            y={dot(x.a,x.b,y.a,y.c),dot(x.a,x.b,y.b,y.d),
               dot(x.c,x.d,y.a,y.c),dot(x.c,x.d,y.b,y.d)};
            if((m>>(rounds-1-i))&1){
                Pair a=em[i](t);
                y={times(a,y.a^y.c),times(a,y.b^y.d),y.a,y.b};
            }
        }
        Pair h=y.a^y.d;
        check((h.zero()|(h^one).zero())==255);
        return (255^h.zero())|((y.a^one).zero()&y.b.zero()&y.c.zero())|t.zero();
    }
    void test()const{
        U x=19;
        auto step=[&](){x=x*0xd6e8feb86659fd93ULL+7;return x;};
        Column a,b,t;
        for(I j=0;j<128;j++){
            for(I i=0;i<8;i++){
                V u=step(),v=step();u^=V(step())<<64;v^=V(step())<<64;
                a.set(i,j?u&mask:i);b.set(i,v&mask);
            }
            Pair y=a.read(0);
            t.put_kept(0,255,times(y,b.read(0)));
            unsigned h=member(y);
            for(I i=0;i<8;i++){
                check(t.get(i)==mul(a.get(i),b.get(i)));
                check(((h>>i)&1)==hit(a.get(i)));
            }
            for(I r=0;r<rounds;r++){
                t.put_kept(0,255,dm[r](y));
                for(I i=0;i<8;i++)check(t.get(i)==dbl[r](a.get(i)));
            }
        }
    }

    vector<I> stream(I h,I limit=0)const{
        if(h<10000)return screen(h);
        V root=trace_power(c,N/h);
        constexpr I block=Column::size;
        Column prev,curr,coef;
        alignas(64) U pos[block+8]={};
        V scale[128];
        for(I i=0;i<128;i++)scale[i]=power(trace_power(root,1+2*i),mask-e);
        check(prime(h)==h);
        if(!limit||limit>h/2)limit=h/2;
        V before=root,next=0;
        vector<I> out;
        for(I start=1;start<=limit;start+=block){
            I n=0;
            for(I i=start;i<=min(start+block-1,limit);i++){
                V a=mul(root,next)^before;
                before=next;next=a;
                pos[n]=i;
                prev.set(n,a);curr.set(n,a);coef.set(n,mul(a,a));n++;
            }
            I i=0;
            for(;i<128&&n>=16;i++){
                Pair y=Pair::constant(scale[i]);
                I count=0;
                for(I j=0;j<n;j+=8){
                    Pair a=prev.read(j),b=curr.read(j),g=coef.read(j);
                    Z t=load(pos+j);
                    unsigned keep=255^member(times(y,b));
                    if(j+8>n)keep&=(1u<<(n-j))-1;
                    Pair x=times(g,b)^a;
                    prev.put_kept(count,keep,b);curr.put_kept(count,keep,x);
                    coef.put_kept(count,keep,g);
                    _mm512_mask_compressstoreu_epi64(pos+count,keep,t);
                    count+=__builtin_popcount(keep);
                }
                n=count;
            }
            for(I j=0;j<n;j++){
                V a=prev.get(j),b=curr.get(j),g=coef.get(j);
                bool ok=true;
                for(I l=i;l<128;l++){
                    if(hit(mul(scale[l],b))){ok=false;break;}
                    V z=mul(g,b)^a;a=b;b=z;
                }
                if(ok)out.push_back(pos[j]);
            }
        }
        return out;
    }
    void run(I limit){
        tail=71;
        factors={5,149,593,184481113,231769777};
        start();
        printf("m=74 tail=71 generator=%s\n",decimal(c).c_str());
        for(I i=3;i<m/2;i+=2)if(gcd(i,I(m))==1){
            setup(i);validate();
            for(I j=0;j<rounds;j++){
                dm[j].build(dbl[j]);
                if((m>>(rounds-1-j))&1)em[j].build(extra[j]);
            }
            test();
            double t=clock();
            printf("k=%u",i);
            I h=factors.back();
            auto a=stream(h,limit);
            if(limit){printf(" pilot %u %zu\n",limit,a.size());return;}
            vector<V> v(a.begin(),a.end());
            printf(" %u/%zu/%zu",h,a.size(),a.size());
            V period=h;
            for(auto it=factors.rbegin()+1;it!=factors.rend();it++){
                h=*it;
                auto r=stream(h);
                v=join(v,period,r,h);period*=h;
                printf(" %u/%zu/%zu",h,r.size(),v.size());
            }
            sort(v.begin(),v.end());
            printf(" :");
            for(V z:v)printf(" %s",decimal(z).c_str());
            printf("\n");fflush(stdout);
            fprintf(stderr,"m=74 k=%u %0.3f CPU sec\n",i,(clock()-t)/CLOCKS_PER_SEC);
        }
    }
};
int main(int argc,char**argv){
    Degree74().run(argc>1?atoi(argv[1]):0);
}
