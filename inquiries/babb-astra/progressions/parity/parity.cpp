// Odd-cycle certificates for quartic progressions. See README.md.
// Build with g++ -O3 -std=c++17 -march=native parity.cpp -o parity
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>

#ifdef NDEBUG
#error Enable assertions
#endif

namespace {
using Row = std::array<int,4>;
using std::vector;

// Low two-bit digits hold (a,b,c), then the k carry colors, oldest first.
// Missing edges have index N here, and zero after graph compression.
vector<Row> transition(int k) {
    const int N = 1 << (2*k+6);
    vector<Row> g(N);
    for (int v=0; v<N; ++v) {
        g[v].fill(N);
        int m[4] = {};
        for (int i=0; i<4; ++i) ++m[(v >> (2*i)) & 3];
        int degree = 0;
        for (int d=0; d<4; ++d) {
            // The candidate five colors consist of a,b,c,d and the incoming carry.
            ++m[d];
            int w = -1, pairs = 0;
            for (int i=0; i<4; ++i) {
                pairs += m[i]/2;
                if (m[i]>=2) w=i;
            }
            if (pairs == 1) {
                const int shift = (v >> 2) & ~(3 << 4);
                g[v][degree++] = shift | (d << 4) | (w << (2*k+4));
            }
            --m[d];
        }
    }
    return g;
}

// Tarjan's algorithm with an explicit DFS stack. Every closed walk lies in
// one strongly connected component. Discard components whose edges always
// reverse DFS-depth parity, as these have no odd closed walks.
vector<int> components(const vector<Row>& g) {
    const int N = int(g.size());
    vector<int> seen(N), low(N), id(N), stack, path;
    vector<std::uint8_t> next(N), parity(N);
    int counter=0;
    auto enter = [&](int v) {
        seen[v]=low[v]=++counter;
        parity[v] = path.size()%2;
        path.push_back(v);
        stack.push_back(v);
    };
    for (int root=0; root<N; ++root) {
        if (seen[root]) continue;
        enter(root);
        while (!path.empty()) {
            int v = path.back();
            if (next[v]<4 && g[v][next[v]]<N) {
                const int w=g[v][next[v]++];
                if (!seen[w]) enter(w);
                else if (!id[w]) low[v]=std::min(low[v],seen[w]);
                continue;
            }
            path.pop_back();
            if (!path.empty()) {
                auto& p=low[path.back()];
                p=std::min(p,low[v]);
            }
            if (low[v]!=seen[v]) continue;
            auto start=stack.size();
            do {
                --start;
                id[stack[start]]=seen[v];
            } while (stack[start]!=v);
            bool keep=false;
            for (auto j=start; j<stack.size() && !keep; ++j) {
                int a=stack[j];
                for (int b:g[a]) {
                    if (b<N && id[b]==id[a] && parity[b]==parity[a]) keep=true;
                }
            }
            if (!keep) {
                for (auto j=start; j<stack.size(); ++j) id[stack[j]]=-1;
            }
            stack.resize(start);
        }
    }
    return id;
}

// A canonical representative names colors 0,1,2,3 in order of appearance.
int canonical(int v,int k) {
    int used=0;
    for (int i=0; i<k+3; ++i) {
        int a=(v>>(2*i))&3;
        if (a>used) return 0;
        if (a==used) ++used;
    }
    return used;
}

struct Graph {
    vector<Row> edges;
    vector<int> full, half;
};

Graph trim(int k) {
    const auto g=transition(k);
    const auto id=components(g);
    const int N=int(g.size());
    Graph h;
    vector<int> dense(N);
    int count=0;
    for (int v=0; v<N; ++v) {
        if (id[v]<0) continue;
        dense[v]=++count;
        const int colors=canonical(v,k);
        assert(colors!=1);
        if (colors>=3) h.full.push_back(count);
        if (colors==2) h.half.push_back(count);
    }
    assert(count==24*int(h.full.size())+12*int(h.half.size()));
    h.edges.resize(count+1); // The row at 0 remains identically zero.
    for (int v=0; v<N; ++v) {
        if (!dense[v]) continue;
        for (int i=0; i<4; ++i) {
            int w=g[v][i];
            if (w<N && id[v]==id[w]) h.edges[dense[v]][i]=dense[w];
        }
    }
    return h;
}

// Pack independent right-hand sides into machine words. Each column
// starts at a basis vector. After r updates its diagonal entry counts the
// closed walks of length r at that vertex, modulo two (or four).
using Word = unsigned __int128;
constexpr int width=128;
template<bool second_bit>
void collect(const Graph& g, const vector<int>& starts, vector<unsigned>& result) {
    const int V=int(g.edges.size());
    vector<Word> lo(V),newlo(V),hi, newhi;
    if (second_bit) { hi.resize(V); newhi.resize(V); }
    for (int base=0; base<int(starts.size()); base+=width) {
        const int len=std::min(width,int(starts.size())-base);
        std::fill(lo.begin(),lo.end(),0);
        if (second_bit) std::fill(hi.begin(),hi.end(),0);
        for (int i=0; i<len; ++i) lo[starts[base+i]]=Word(1)<<i;
        for (int r=1; r<int(result.size()); ++r) {
            for (int v=1; v<V; ++v) {
                const auto [a,b,c,d]=g.edges[v];
                const Word p=lo[a]^lo[b], q=lo[c]^lo[d];
                newlo[v]=p^q;
                if (second_bit) {
                    newhi[v]=hi[a]^hi[b]^hi[c]^hi[d]
                            ^(lo[a]&lo[b])^(lo[c]&lo[d])^(p&q);
                }
            }
            lo.swap(newlo);
            if (second_bit) hi.swap(newhi);
            if (!(r&1) || r<5) continue;
            for (int i=0; i<len; ++i) {
                int v=starts[base+i];
                if (second_bit) assert(((lo[v]>>i)&1)==0);
                result[r]^=unsigned(((second_bit ? hi[v] : lo[v])>>i)&1);
            }
        }
    }
}
} // namespace

int main(int argc,char** argv) {
    if (argc!=3) {
        std::cerr<<"usage: parity k n_max   (1 <= k <= 8)\n"
                     "       parity k --stats (1 <= k <= 10)\n";
        return 2;
    }
    const bool stats=std::string(argv[2])=="--stats";
    const int k=std::stoi(argv[1]), n_max=stats ? 5 : std::stoi(argv[2]);
    if (k<1 || k>(stats ? 10 : 8) || n_max<5) return 2;
    const auto g=trim(k);
    std::cerr<<"k="<<k<<" vertices="<<g.edges.size()-1
             <<" full="<<g.full.size()<<" half="<<g.half.size()<<"\n";
    if (stats) return 0;
    vector<unsigned> result(n_max+1);
    collect<false>(g,g.full,result);
    collect<true>(g,g.half,result);
    for (int n=5; n<=n_max; n+=2) if (std::gcd(k,n)==1) {
        int t=1;
        while ((k*t)%n!=1 && (k*t)%n!=n-1) ++t;
        std::cout<<k<<','<<n<<','<<t<<','<<result[n]<<'\n';
    }
}
