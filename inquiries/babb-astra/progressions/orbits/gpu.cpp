// Host for the optional CUDA orbit search. Run in the progression directory.
// NVRTC compiles the kernel in memory. CPU arithmetic replays each match.
#include <cuda.h>
#include <nvrtc.h>
#include <algorithm>
#include <bit>
#include <cassert>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <iterator>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef NDEBUG
#error This search requires assertions.
#endif

using W = uint32_t;
using L = uint64_t;
using U = __uint128_t;
using namespace std;
using Clock = chrono::steady_clock;
struct V { W a,b,c; };
struct Row { V d,e,f,g; };
struct Event { V x; W distance; L id; };
static_assert(sizeof(Event)==24 && sizeof(Row)==48);
constexpr unsigned stride = 32768, output = 65536, rounds=512;
V pack(U x) { return {W(x),W(x>>32),W(x>>64)}; }
U unpack(V x) { return x.a|(U(x.b)<<32)|(U(x.c)<<64); }

void check(CUresult r) {
    if(r != CUDA_SUCCESS){
        const char *s;
        cuGetErrorString(r,&s);
        throw runtime_error(s);
    }
}
void check(nvrtcResult r){
    if(r!=NVRTC_SUCCESS) throw runtime_error(nvrtcGetErrorString(r));
}
template<class T> struct Buffer {
    CUdeviceptr p;
    Buffer(size_t count){ check(cuMemAlloc(&p,count*sizeof(T))); }
    void send(const T *data,size_t n){ check(cuMemcpyHtoD(p,data,n*sizeof(T))); }
    void receive(T *data,size_t n){ check(cuMemcpyDtoH(data,p,n*sizeof(T))); }
    ~Buffer(){ cuMemFree(p); }
    Buffer(const Buffer&)=delete;
};
CUfunction load(int n,int tail,L seed,int dist){
    check(cuInit(0));
    CUdevice dev;
    check(cuDeviceGet(&dev,0));
    int maj,min;
    check(cuDeviceGetAttribute(&maj,CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MAJOR,dev));
    check(cuDeviceGetAttribute(&min,CU_DEVICE_ATTRIBUTE_COMPUTE_CAPABILITY_MINOR,dev));
    CUcontext ctx;
    check(cuCtxCreate(&ctx,CU_CTX_SCHED_BLOCKING_SYNC,dev));
    ifstream in("orbits/device.cu");
    if(!in) throw runtime_error("run from the progression directory");
    string code(istreambuf_iterator<char>(in),{});
    nvrtcProgram p;
    check(nvrtcCreateProgram(&p,code.c_str(),"device.cu",0,nullptr,nullptr));
    vector<string> options{
        "-DN="+to_string(n),"-DTAIL="+to_string(tail),"-DSEED="+to_string(seed)+"ull",
        "-DDIST="+to_string(dist),"-DSTRIDE="+to_string(stride),"-DOUTPUT="+to_string(output),
        "-DCAP="+to_string(16u<<dist),"--gpu-architecture=sm_"+to_string(maj*10+min),"--std=c++17"};
    vector<const char*> args;
    for(auto& s:options) args.push_back(s.c_str());
    auto r=nvrtcCompileProgram(p,args.size(),args.data());
    size_t len;
    check(nvrtcGetProgramLogSize(p,&len));
    vector<char> log(len);
    check(nvrtcGetProgramLog(p,log.data()));
    cerr<<log.data();
    check(r);
    check(nvrtcGetCUBINSize(p,&len));
    vector<char> binary(len);
    check(nvrtcGetCUBIN(p,binary.data()));
    check(nvrtcDestroyProgram(&p));
    CUmodule m;
    CUfunction f;
    check(cuModuleLoadData(&m,binary.data()));
    check(cuModuleGetFunction(&f,m,"walk"));
    int regs;
    check(cuFuncGetAttribute(&regs,CU_FUNC_ATTRIBUTE_NUM_REGS,f));
    cerr<<"compiled, "<<regs<<" registers\n";
    return f;
}

inline U cl(L a,L b) {
    return U(_mm_clmulepi64_si128(_mm_cvtsi64_si128(a),_mm_cvtsi64_si128(b),0));
}
string hexstr(U x){
    string s;
    do { s+="0123456789abcdef"[x&15]; x>>=4; } while(x);
    reverse(s.begin(),s.end());
    return s;
}
L mix(L x) {
    x^=x>>30; x*=0xbf58476d1ce4e5b9ULL;
    x^=x>>27; x*=0x94d049bb133111ebULL;
    return x^(x>>31);
}

template<int N,int tail> struct Search {
    static constexpr int bytes=(N+7)/8;
    static constexpr U mask=(U(1)<<N)-1;
    static_assert(64<N && N<=89);
    int t;
    L seed;
    Row rows[bytes*256]{};
    V cols[bytes*256]{};
    static U mul(U a,U b){
        U lo=cl(L(a),L(b)),hi=cl(L(a>>64),L(b>>64));
        U mid=cl(L(a),L(b>>64))^cl(L(a>>64),L(b));
        U p=lo^(mid<<64)^(cl(L(hi^(mid>>64)),tail)<<(128-N));
        return (p&mask)^cl(L(p>>N),tail);
    }
    static U sq(U x){ return mul(x,x); }
    static U slow(U x,U y){
        U z=0;
        while(y){
            if(y&1) z^=x;
            y>>=1; x<<=1;
            if(x>>N) x^=(U(1)<<N)|tail;
        }
        return z;
    }
    U slowD(U x)const{
        U a=1,b=1;
        for(int j=0;j<4;j++){
            a=slow(a,x); b=slow(b,x^1);
            for(int k=0;k<t;k++) x=slow(x,x);
        }
        return a^b;
    }

    Search(int t,L seed):t(t),seed(seed){
        U powers[N+1][8*bytes]{},normal[8*bytes]{};
        for(int j=0;j<N;j++){
            powers[0][j]=U(1)<<j;
            for(int i=1;i<=N;i++) powers[i][j]=sq(powers[i-1][j]);
            assert(powers[N][j]==powers[0][j]);
        }
        static_assert((tail&1)&&!(popcount(W(tail))&1));
        for(int k=1;;k++){
            assert(k<4096);
            L f=mix(k);
            U piv[N]{};
            int rank=0;
            for(int j=0;j<N;j++){
                U v=0;
                for(int i=0;i<N;i++) v|=U(popcount(L(powers[i][j])&f)&1)<<i;
                normal[j]=v;
                while(v){
                    int i=L(v)?countr_zero(L(v)):64+countr_zero(L(v>>64));
                    if(!piv[i]) { piv[i]=v; rank++; break; }
                    v^=piv[i];
                }
            }
            if(rank==N) break;
        }
        for(int i=0;i<bytes;i++) for(unsigned x=1;x<256;x++){
            int j=8*i+countr_zero(x),r=i*256+(x&(x-1));
            U z=powers[0][j];
            rows[i*256+x]={
                pack(unpack(rows[r].d)^z^powers[t][j]),
                pack(unpack(rows[r].e)^z^powers[2*t%N][j]),
                pack(unpack(rows[r].f)^z^powers[3*t%N][j]),
                pack(unpack(rows[r].g)^z^powers[1][j])};
            cols[i*256+x]=pack(unpack(cols[r])^normal[j]);
        }
        for(L i=1;i<=16;i++) {
            auto x=start(i);
            assert(deriv(x)==slowD(x));
            assert(next(x)==next(sq(x)^1));
        }
    }
    U deriv(U x)const{
        U a=0,b=0,c=0,d=0;
        for(int i=0;i<bytes;i++){
            auto r=rows[256*i+W(x&255)];
            a^=unpack(r.d); b^=unpack(r.e); c^=unpack(r.f); d^=unpack(r.g);
            x>>=8;
        }
        return mul(mul(a^1,b^1),c^1)^mul(d,a^b^c);
    }
    U permute(U v)const{
        auto [a,b,c]=pack(v);
        a^=W(seed); b^=W(seed>>32);
        b+=a*0xa931b95dU;
        c=(c^(b>>3))&W(mask>>64);
        a^=c*0x792583f9U;
        a+=b*0x5bd1e995U; b^=a>>11; a^=a>>16;
        return unpack({a,b,c});
    }
    U start(L id)const{ return permute((mask&(~U(0)<<64))|id); }
    U next(U x)const{
        U d=deriv(x),y=0;
        for(int i=0;i<bytes;i++) {y^=unpack(cols[256*i+(d&255)]); d>>=8;}
        if(!y) return permute(0);
        U c=y,r=y;
        for(int i=1;i<N && (c&(c-1));i++){
            r=(r>>1)|((r&1)<<(N-1));
            if(c&r) c&=r;
        }
        int b=L(c)?countr_zero(L(c)):64+countr_zero(L(c>>64));
        return permute(((y>>b)|(y<<(N-b)))&mask);
    }
    U replay(L id,W length)const{
        U x=start(id);
        while(length--) x=next(x);
        return x;
    }
    bool match(Event a,Event b)const{
        if(a.distance<b.distance) swap(a,b);
        U x=replay(a.id,a.distance-b.distance), y=start(b.id);
        if(x==y) return false;
        for(W j=0;j<b.distance;j++){
            U u=next(x),v=next(y);
            if(u==v){
                U dx=deriv(x),dy=deriv(y);
                for(int k=0;k<N;k++){
                    if(dx==dy && (x^y)>1) {
                        assert(slowD(x)==slowD(y));
                        cout<<N<<','<<t<<','<<tail<<','<<hexstr(x)<<','<<hexstr(y)<<endl;
                        cerr<<"ids "<<a.id<<" "<<b.id<<" lengths "<<a.distance<<" "<<b.distance
                            <<" rotation "<<k<<"\n";
                        return true;
                    }
                    dy=sq(dy); y=sq(y);
                }
                return false;
            }
            x=u; y=v;
        }
        throw runtime_error("replay diverged");
    }
    bool run(int bits)const{
        constexpr int dist=N<71?14:N<81?17:N<85?19:21;
        auto f=load(N,tail,seed,dist);
        Buffer<Row> table(bytes*256);
        Buffer<V> normal(bytes*256);
        Buffer<Event> states(stride),events(output);
        Buffer<W> count(1);
        table.send(rows,bytes*256); normal.send(cols,bytes*256);
        vector<Event> result(output);
        L slots=L(1)<<clamp(bits-dist+1,15,24);
        vector<Event> seen(slots);
        L stored=0,joins=0,steps=0,limit=L(1)<<bits;
        W reset=1;
        int len=rounds;
        void *args[]={&table.p,&normal.p,&states.p,&events.p,&count.p,&len,&reset};
        auto begin=Clock::now(),last=begin;
        auto report=[&](){
            double sec=chrono::duration<double>(Clock::now()-begin).count();
            cerr<<"n="<<N<<" t="<<t<<" steps="<<steps<<" events="<<stored<<" joins="<<joins
                <<" seconds="<<sec<<" Msteps/s="<<steps/sec/1e6<<endl;
        };
        while(steps<limit){
            W size=0;
            count.send(&size,1);
            check(cuLaunchKernel(f,stride/128,1,1,128,1,1,0,nullptr,args,nullptr));
            count.receive(&size,1);
            if(size>output) throw runtime_error("event buffer full");
            if(reset){
                states.receive(result.data(),64);
                for(int i=0;i<64;i++){
                    auto a=result[i];
                    assert(a.id%stride==W(i+1));
                    assert(unpack(a.x)==replay(a.id,a.distance));
                }
                reset=0;
            }
            steps+=stride*len;
            if(size)events.receive(result.data(),size);
            for(W j=0;j<size;j++){
                auto a=result[j];
                if(stored>=slots*3/4){
                    fill(seen.begin(),seen.end(),Event{});
                    stored=0;
                }
                U end=unpack(a.x);
                L index=mix(L(end>>dist)^L(end>>64))&(slots-1);
                while(seen[index].id && unpack(seen[index].x)!=end)
                    index=(index+1)&(slots-1);
                if(seen[index].id){
                    joins++;
                    if(match(seen[index],a)){report();return true;}
                } else stored++;
                seen[index]=a;
            }
            if(steps==limit || Clock::now()-last>chrono::seconds(30)){
                report();last=Clock::now();
            }
        }
        return false;
    }
};
int main(int argc,char **argv){
    if(argc!=5){cerr<<"gpu n t log2_steps seed\n";return 2;}
    int n=stoi(argv[1]),t=stoi(argv[2]),bits=stoi(argv[3]);
    L salt=stoull(argv[4]);
    assert(t>0&&2*t<n&&bits>=24&&bits<=47);
    switch(n){
    case 67:return !Search<67,39>(t,salt).run(bits);
    case 71:return !Search<71,43>(t,salt).run(bits);
    case 73:return !Search<73,29>(t,salt).run(bits);
    case 79:return !Search<79,29>(t,salt).run(bits);
    case 83:return !Search<83,149>(t,salt).run(bits);
    case 89:return !Search<89,105>(t,salt).run(bits);
    default:return 2;
    }
}
