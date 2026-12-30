// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Projective power sums for dimension 180. Independent order and a fast filter on the largest coordinate.
#define EMBED_LIFT
#include "lift180.cpp"
using Z=__m512i;
constexpr V Q=V(1)<<90, M=Q-1, N=Q+1, H=29247661, P=N/H;
constexpr U lo30=(U(1)<<30)-1,lo60=(U(1)<<60)-1;
constexpr int Amax=23,block=2048;
inline Z z(U x){return _mm512_set1_epi64(x);}
inline V shift(V x,I a){
    for(I i=0;i<a;i++){
        x+=x;
        if(x>=N)x-=N;
    }
    return x;
}
struct Col{
    // A progression x+r*step (mod N), with step a multiple of P.
    I first,step;
    V base;
    void init(V x,V d){
        first=x/P; step=d/P; base=x%P;
        check(d%P==0);
    }
    Z start(I r) const{
        alignas(64) U a[8];
        for(U j=0;j<8;j++)a[j]=(first+(r+j)*step)%H;
        return _mm512_load_si512(a);
    }
    void eval(Z v,Z &lo,Z &hi)const{
        Z u=_mm512_mul_epu32(v,z(U(P)&lo30))+z(U(base)&lo30);
        hi=_mm512_mullo_epi64(v,z(U(P>>30)))+z(U(base>>30))+_mm512_srli_epi64(u,30);
        lo=(u&z(lo30))|_mm512_slli_epi64(hi,30);
    }
    void next(Z &v)const{
        v+=z((U(step)*8)%H);
        v=_mm512_min_epu64(v,v-z(H));
    }
};
struct Filter{
    I k,R;
    V G;
    struct Test {U mask; V b; I goal;};
    Test tests[Amax+1];
    pair<V,V> coeff(V t)const{
        V y=shift(t,k);
        return {shift((t+y)%N,(R+179)%180),shift((t+N-y)%N,(R+179)%180)};
    }
    bool scalar(V t,I a)const{
        auto [x,y]=coeff(t);
        auto [mask,b,goal]=tests[a];
        bool bit=false;
        auto term=[&](V v){
            v%=N;
            bit^=(v<Q&&!(U(v)&mask));
            v=(v+1)%N;
            bit^=(v<Q&&!(U(v)&mask));
        };
        for(V u:{x,y}){
            if(!a)term(b+u);
            else for(V v:{x,y}){
                V w=shift(v,a);
                term(b+u+w);
                term(b+u+N-w);
            }
        }
        return bit;
    }
    void init(I i,V reference){
        k=i==1?18:i;
        I p=3*k%90;
        R=p>45?90-p:0;
        if(i==1){
            R=53;
            G=(V(1)<<36)+(V(1)<<18)+1;
        }else G=(V(1)<<min(p,90-p))+1;
        for(I a=0;a<=Amax;a++){
            V mask=G*(a?((V(1)<<a)+1):1)+1;
            check(mask<(V(1)<<64) && !(mask&1));
            tests[a]={U(mask),(M-mask-1)/2,0};
            tests[a].goal=scalar(reference,a);
        }
    }
    static inline Z shift_lo(Z l,Z h,I a){
        return _mm512_slli_epi64(l,a)-_mm512_srli_epi64(h,60-a);
    }
    static inline Z shift_hi(Z l,Z h,I a){
        return ((_mm512_slli_epi64(h,a)&z(lo60))|_mm512_srli_epi64(l&z(lo30),30-a));
    }
    static inline void term(Z l,Z h,Z mask,I &bit,I &skip){
        // l=V mod 2^64 and |h-V/2^30|<4. Near wraparound keep the
        // whole candidate. Otherwise h>>60 is exactly floor(V/(2^90+1)).
        skip|=_mm512_cmplt_epu64_mask((h+z(8))&z(lo60),z(17));
        Z r=l-_mm512_srai_epi64(h,60);
        bit^=I(_mm512_test_epi64_mask(r,mask))^I(_mm512_test_epi64_mask(r+z(1),mask));
    }
    static inline void twoterms(Z l,Z h,Z dl,Z dh,Z mask,I &bit,I &skip){
        term(l+dl,h+dh,mask,bit,skip);
        term(l-dl,h-dh,mask,bit,skip);
    }
    inline I keep(Z x,Z u,Z y,Z v,I a)const{
        auto [mask,b,goal]=tests[a];
        Z w=z(mask),L=z(U(b)),H=z(U(b>>30));
        I bit=goal?0:255,skip=0;
        if(!a){
            term(L+x,H+u,w,bit,skip);
            term(L+y,H+v,w,bit,skip);
        }else{
            Z dx=shift_lo(x,u,a),du=shift_hi(x,u,a);
            Z dy=shift_lo(y,v,a),dv=shift_hi(y,v,a);
            twoterms(L+x,H+u,dx,du,w,bit,skip);
            twoterms(L+x,H+u,dy,dv,w,bit,skip);
            twoterms(L+y,H+v,dx,du,w,bit,skip);
            twoterms(L+y,H+v,dy,dv,w,bit,skip);
        }
        return bit|skip;
    }
    void scan(V t0,vector<V>&out,I limit=H)const{
        auto [x,y]=coeff(t0);
        auto [dx,dy]=coeff(P);
        Col X,Y;
        X.init(x,dx);Y.init(y,dy);
        Z a=X.start(0),b=Y.start(0),j=_mm512_set_epi64(7,6,5,4,3,2,1,0);
        alignas(64) U g[5][block]={};
        for(I start=0;start<limit;start+=block){
            I count=min(I(block),limit-start);
            for(I h=0;h<=Amax&&count;h++){
                I left=0;
                for(I i=0;i<count;i+=8){
                    Z l,u,r,v,k;
                    if(!h){
                        X.eval(a,l,u); Y.eval(b,r,v);
                        X.next(a);Y.next(b);
                        k=j;j+=z(8);
                    }else{
                        l=_mm512_load_si512(g[0]+i);u=_mm512_load_si512(g[1]+i);
                        r=_mm512_load_si512(g[2]+i);v=_mm512_load_si512(g[3]+i);
                        k=_mm512_load_si512(g[4]+i);
                    }
                    I m=keep(l,u,r,v,h);
                    if(i+8>count)m&=(1u<<(count-i))-1;
                    _mm512_mask_compressstoreu_epi64(g[0]+left,m,l);
                    _mm512_mask_compressstoreu_epi64(g[1]+left,m,u);
                    _mm512_mask_compressstoreu_epi64(g[2]+left,m,r);
                    _mm512_mask_compressstoreu_epi64(g[3]+left,m,v);
                    _mm512_mask_compressstoreu_epi64(g[4]+left,m,k);
                    left+=popcount(m);
                }
                count=left;
            }
            for(I i=0;i<count;i++){
                V t=t0+P*g[4][i];
                if(t%H)out.push_back(min(t,N-t));
            }
        }
    }
};
vector<V> exact(const Field<90> &f,const vector<V>& candidates){
    V scale[96];
    for(I j=0;j<96;j++)scale[j]=f.power(f.trace_power(f.c,2*j+1),M-f.e);
    vector<V> out;
    for(V t:candidates){
        V prev=f.trace_power(f.c,t),curr=prev,twice=f.mul(prev,prev);
        I i=0;
        while(i<96&&!f.hit(f.mul(curr,scale[i]))){
            V u=f.mul(twice,curr)^prev;
            prev=curr;curr=u;
            i++;
        }
        if(i==96)out.push_back(t);
    }
    sort(out.begin(),out.end());
    return out;
}
void run(I i){
    Field<90> f;
    f.tail=45;
    f.factors={13,25,37,41,61,109,181,1321,54001,29247661};
    f.dob=(i==1);
    f.frob.build(f,18);
    f.init_trace();
    f.start();
    check(f.c==9);
    f.setup(i);
    if(f.dob)f.e=M/((V(1)<<18)-1)-2;
    f.validate();
    vector<V> v;
    V period=1;
    for(auto it=f.factors.rbegin()+1;it!=f.factors.rend();it++){
        I h=*it;
        auto r=f.screen(h);
        if(period==1)v.assign(r.begin(),r.end());
        else v=f.join(v,period,r,h);
        period*=h;
    }
    check(period==P);
    vector<V> targets;
    if(i==1){
        V t=(V(1)<<36)+(V(1)<<72)+N-(V(1)<<18)-(V(1)<<54)-1;
        targets={min(t%N,N-t%N)};
    }else targets={f.e,f.e+(V(2)<<i)};
    vector<V> reduced;
    for(V t:targets)reduced.push_back(min(t%P,P-t%P));
    sort(v.begin(),v.end());sort(reduced.begin(),reduced.end());
    check(v==reduced);
    Filter filter;
    filter.init(i,targets.front());
    for(V t:targets)for(I a=0;a<=Amax;a++)
        check(filter.scalar(t,a)==filter.tests[a].goal);
    vector<V> out;
    for(V t:v){
        // Cross-check a prefix with the scalar formula.
        vector<V> prefix;
        filter.scan(t,prefix,512);
        for(I j=0;j<512;j++){
            V x=t+P*j;
            bool ok=x%H!=0;
            for(I a=0;ok&&a<=Amax;a++)ok=filter.scalar(x,a)==filter.tests[a].goal;
            if(ok)check(find(prefix.begin(),prefix.end(),min(x,N-x))!=prefix.end());
        }
        filter.scan(t,out);
    }
    auto survivors=exact(f,out);
    check(survivors==targets);
    printf("%c%u %zu %zu %zu :",f.dob?'D':'K',i,v.size(),U(H)*v.size(),out.size());
    for(V z:survivors)printf(" %s",decimal(z).c_str());
    puts("");check(fflush(stdout)==0);
}
int main(){
    double start=omp_get_wtime();
    for(I i=3;i<45;i+=2)if(gcd(i,90u)==1){
        run(i);fprintf(stderr,"K%u %.3fs\n",i,omp_get_wtime()-start);
    }
    run(1);fprintf(stderr,"D1 %.3fs\n",omp_get_wtime()-start);
}
