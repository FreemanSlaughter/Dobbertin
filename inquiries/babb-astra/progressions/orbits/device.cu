// Optional GPU walk. The host supplies linear transformations over F_2.
// NVRTC supplies N, TAIL, SEED, DIST, STRIDE, OUTPUT and CAP at compile time.
using W = unsigned;
using L = unsigned long long;
struct V { W a,b,c; };
struct Row { V d,e,f,g; };
struct State { V x; W distance; L id; };
struct Event { V x; W distance; L id; };
constexpr W mask = (1u << (N-64)) - 1;
constexpr int bytes = (N+7)/8;
#define FN __device__ __forceinline__
FN V operator^(V a, V b) { return {a.a^b.a,a.b^b.b,a.c^b.c}; }
FN V operator&(V a,V b) { return {a.a&b.a,a.b&b.b,a.c&b.c}; }
FN bool nonzero(V a) { return (a.a|a.b|a.c)!=0; }
FN W fuse(W a,W b,int d) {
    return __funnelshift_r(a,b,d);
}
FN V fold(V h) {
    V r={0,0,0};
    #pragma unroll
    for(int i=0;i<8;i++) if((TAIL>>i)&1) {
        if(i==0) r=r^h;
        else r=r^V{h.a<<i,__funnelshift_l(h.a,h.b,i),__funnelshift_l(h.b,h.c,i)};
    }
    return r;
}
FN V product(V x,V y) {
    W q0=0,q1=0,q2=0,q3=0,q4=0,q5=0;
    #pragma unroll
    for(int i=0;i<32;i++){
        W a=x.a<<i;
        W b=__funnelshift_l(x.a,x.b,i);
        W c=__funnelshift_l(x.b,x.c,i);
        W d=__funnelshift_l(x.c,0,i);
        W h=-((y.a>>i)&1u);
        q0^=a&h; q1^=b&h; q2^=c&h; q3^=d&h;
        h=-((y.b>>i)&1u);
        q1^=a&h; q2^=b&h; q3^=c&h; q4^=d&h;
        if(i<N-64){
            h=-((y.c>>i)&1u);
            q2^=a&h; q3^=b&h; q4^=c&h; q5^=d&h;
        }
    }
    V r=V{q0,q1,q2&mask}^fold({fuse(q2,q3,N-64),fuse(q3,q4,N-64),fuse(q4,q5,N-64)});
    W hi=r.c>>(N-64);
    r.c&=mask;
    return r^fold({hi,0,0});
}
FN W byte(V x,int i){
    return ((i<4?x.a:i<8?x.b:x.c)>>(8*(i%4)))&255;
}
FN V derivative(V x,const Row *__restrict__ rows){
    Row r={{1,0,0},{1,0,0},{1,0,0},{0,0,0}};
    #pragma unroll
    for(int i=0;i<bytes;i++){
        auto v=rows[256*i+byte(x,i)];
        r={r.d^v.d,r.e^v.e,r.f^v.f,r.g^v.g};
    }
    return product(product(r.d,r.e),r.f)^product(r.g,r.d^r.e^r.f^V{1,0,0});
}
FN V normal(V x,const V *__restrict__ cols){
    V a={0,0,0};
    #pragma unroll
    for(int i=0;i<bytes;i++) a=a^cols[256*i+byte(x,i)];
    return a;
}
// Keep every rotation having the lexicographically largest prefix so far.
FN V canonical(V x){
    if(!nonzero(x)) return x;
    V cand=x, r=x;
    #pragma unroll 4
    for(int k=1;k<N;k++) {
        r={fuse(r.a,r.b,1),fuse(r.b,r.c,1),(r.c>>1)|((r.a&1u)<<(N-65))};
        V z=cand&r;
        if(nonzero(z)) cand=z;
        if(k%4==0 && __popc(cand.a)+__popc(cand.b)+__popc(cand.c)==1) break;
    }
    int b=cand.a?__ffs(cand.a)-1:cand.b?__ffs(cand.b)+31:__ffs(cand.c)+63;
    W c=x.c|(x.a<<(N-64)),d=__funnelshift_l(x.a,x.b,N-64);
    W e=__funnelshift_l(x.b,x.c,N-64),f=x.c>>(96-N);
    W u=b<32?x.a:b<64?x.b:c;
    W v=b<32?x.b:b<64?c:d;
    W w=b<32?c:b<64?d:e;
    W t=b<32?d:b<64?e:f;
    return {fuse(u,v,b),fuse(v,w,b),fuse(w,t,b)&mask};
}
FN V permute(V x) {
    x.a ^= W(SEED);
    x.b ^= W(SEED>>32);
    x.b += x.a*0xa931b95dU;
    x.c = (x.c^(x.b>>3)) & mask;
    x.a ^= x.c*0x792583f9U;
    x.a += x.b*0x5bd1e995U;
    x.b ^= x.a>>11;
    x.a ^= x.a>>16;
    return x;
}
FN V start(L id){
    return permute({W(id),W(id>>32),mask});
}
extern "C" __global__ void walk(const Row *rows,const V *cols, State *state,
                                 Event *out,W *size,int rounds,W reset){
    W i=blockIdx.x*blockDim.x+threadIdx.x;
    State s;
    if(reset) s={start(L(i)+1),0,L(i)+1};
    else s=state[i];
    #pragma unroll 1
    for(int j=0;j<rounds;j++){
        s.x=permute(canonical(normal(derivative(s.x,rows),cols)));
        ++s.distance;
        if((s.x.a&((1u<<DIST)-1))==0 || s.distance>=CAP){
            if((s.x.a&((1u<<DIST)-1))==0){
                W index=atomicAdd(size,1U);
                if(index<OUTPUT) out[index]={s.x,s.distance,s.id};
            }
            s.id+=STRIDE;
            s.x=start(s.id);
            s.distance=0;
        }
    }
    state[i]=s;
}
