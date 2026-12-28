// g++ -std=c++20 -O3 -mpclmul verify.cpp -o verify
// ./verify witnesses.csv [additional.csv ...]   or   ./verify < witnesses.csv
//
// Row format: p,q,b,c,tailp,tailq,trialnum,u0,...,u(p-1),z0,...,z(p-1).
// The first seven fields are decimal, all remaining fields hexadecimal.
// Each entry is sum_i coefficient[i](V) T^i in the field defined by
// T^p + tailp and V^q + tailq. Bit i encodes a coefficient of degree i.
// Check each certificate directly. Coverage is checked separately.
#include <algorithm>
#include <array>
#include <bit>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <immintrin.h>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

namespace {
using Word = std::uint64_t;
using Wide = __uint128_t;
using View = std::string_view;
constexpr int max_words = 32;
using Coeff = std::array<Word, max_words>;
using Element = std::vector<Coeff>;

void require(bool ok, const char* description) {
    if (!ok) throw std::runtime_error(description);
}

Word integer(View text, int base) {
    Word value = 0;
    auto [end, ec] = std::from_chars(text.data(), text.data()+text.size(), value, base);
    require(!text.empty() && ec==std::errc{} && end==text.data()+text.size(),
            "invalid or overflowing integer");
    return value;
}

bool prime(int n) {
    if (n < 2) return false;
    for (int i=2; i*i<=n; ++i) if (n%i==0) return false;
    return true;
}

// Carryless multiplication of two binary polynomials of degree at most 63.
inline Wide product(Word a, Word b) {
    return std::bit_cast<Wide>(_mm_clmulepi64_si128(
        _mm_cvtsi64_si128(a), _mm_cvtsi64_si128(b), 0));
}

struct Field {
    int q, words, shift;
    Word tail, mask;

    Field(int degree, Word low)
        : q(degree), words((q+63)/64), shift(q%64), tail(low),
          mask((Word(1)<<shift)-1) {
        require(q>=3 && q%2==1 && words<=max_words, "unsupported degree");
        require(words!=1 || tail<=mask, "tail has degree too large");
    }

    // Long division in blocks. The 64 bits starting at q+64*i represent
    // the corresponding quotient block. Replace V^q by tail. For small
    // degrees the replacement can intersect the same block, so repeat.
    inline void reduce(Word* z) const {
        for (int i=words-1; i>=0; --i) {
            int k=i+words-1;
            while (true) {
                Word high=(z[k]>>shift) | (z[k+1]<<(64-shift));
                if (!high) break;
                z[k]&=mask;
                z[k+1]=0;
                Wide folded=product(high,tail);
                z[i]^=Word(folded);
                z[i+1]^=Word(folded>>64);
            }
        }
    }

    inline void square(Coeff& v) const {
        Word z[2*max_words];
        // In characteristic two the cross terms between words vanish.
        for (int i=0;i<words;++i) {
            Wide t=product(v[i],v[i]);
            z[2*i]=Word(t);
            z[2*i+1]=Word(t>>64);
        }
        reduce(z);
        std::copy_n(z,words,v.begin());
    }

    inline void add(Coeff& x, const Coeff& y) const {
        for (int i=0;i<words;++i) x[i]^=y[i];
    }

    // Accumulate a product into one coefficient of a polynomial in T.
    inline void accumulate(Coeff& r, const Coeff& x, const Coeff& y) const {
        Word z[2*max_words];
        std::fill_n(z,2*words,Word(0));
        for (int i=0;i<words;++i) {
            if (x[i]==0) continue;
            for (int j=0;j<words;++j) {
                Wide t=product(x[i],y[j]);
                z[i+j]^=Word(t);
                z[i+j+1]^=Word(t>>64);
            }
        }
        reduce(z);
        for (int i=0;i<words;++i) r[i]^=z[i];
    }

    Coeff decode(View hex) const {
        if (hex.starts_with("0x") || hex.starts_with("0X")) hex.remove_prefix(2);
        require(!hex.empty(), "missing coefficient");
        Coeff a{};
        for (int i=0; !hex.empty(); ++i) {
            auto len=std::min<std::size_t>(16,hex.size());
            auto w=integer(hex.substr(hex.size()-len),16);
            if (i<words) a[i]=w;
            else require(w==0,"coefficient has degree too large");
            hex.remove_suffix(len);
        }
        require(a[words-1]<=mask,"coefficient has degree too large");
        return a;
    }

    // The only composite degree used in a tensor factor is 9. The test
    // X^(2^q)=X first restricts every irreducible factor degree to a
    // divisor of q. For prime q, exclude degrees 1 by testing 0 and 1.
    // For q=9, additionally exclude common factors with X^8+X.
    bool irreducible() const {
        if (!(tail&1) || (std::popcount(tail)&1)) return false;
        if (q==9) {
            Word a=(Word(1)<<9) | tail, b=(Word(1)<<8) | 2;
            while (b) {
                while (std::bit_width(a)>=std::bit_width(b))
                    a^=b<<(std::bit_width(a)-std::bit_width(b));
                std::swap(a,b);
            }
            if (a!=1) return false;
        } else if (!prime(q)) return false;
        Coeff x{2};
        for (int i=0;i<q;++i) square(x);
        return x==Coeff{2};
    }
};

struct Tensor {
    const Field& K;
    int p;
    Word tail;
    Tensor(const Field& large, int small_degree, Word small_tail)
        : K(large), p(small_degree), tail(small_tail) {}

    void add(Element& x, const Element& y) const {
        for (int i=0;i<p;++i) K.add(x[i],y[i]);
    }

    // Multiply in K[T], then perform ordinary monic long division by
    // T^p+tail. This also works when the small factor has degree 9.
    Element multiply(const Element& x, const Element& y) const {
        Element z(2*p-1);
        for (int i=0;i<p;++i)
            for (int j=0;j<p;++j)
                K.accumulate(z[i+j],x[i],y[j]);
        for (int i=2*p-2;i>=p;--i)
            for (Word t=tail;t;t&=t-1)
                K.add(z[i-p+std::countr_zero(t)],z[i]);
        z.resize(p);
        return z;
    }

    Word small_power(int i, int exponent) const {
        Word x=Word(1)<<i, modulus=(Word(1)<<p)|tail;
        for (int j=0;j<exponent%p;++j) {
            Word y=Word(product(x,x));
            while (int(std::bit_width(y))>p)
                y^=modulus<<(std::bit_width(y)-1-p);
            x=y;
        }
        return x;
    }

    // Apply Frobenius separately on the two tensor factors. Consecutive
    // squaring in K computes both requested powers in a single pass.
    void conjugates(const Element& x, int b, int c, Element& xb, Element& xc) const {
        int r=b%K.q, s=c%K.q;
        if (r>s) return conjugates(x,c,b,xc,xb);
        for (int i=0;i<p;++i) {
            Coeff w=x[i];
            if (w!=Coeff{} && w!=Coeff{1}) {
                for (int j=0;j<r;++j) K.square(w);
            }
            for (Word t=small_power(i,b);t;t&=t-1)
                K.add(xb[std::countr_zero(t)],w);
            if (w!=Coeff{} && w!=Coeff{1}) {
                for (int j=r;j<s;++j) K.square(w);
            }
            for (Word t=small_power(i,c);t;t&=t-1)
                K.add(xc[std::countr_zero(t)],w);
        }
    }

    // Expand f(x+1)+f(x) for f(x)=x*x_b*x_c.
    // The result is 1+x+x_b+x_c+x*x_b+(x+x_b)*x_c.
    Element derivative(const Element& x, int b, int c) const {
        Element xb(p),xc(p);
        conjugates(x,b,c,xb,xc);
        Element out=multiply(x,xb);
        add(xb,x);
        add(out,multiply(xb,xc));
        add(out,xb);
        add(out,xc);
        out[0][0]^=1;
        return out;
    }
};


struct Verifier {
    std::set<std::pair<int,Word>> tested;
    std::uint64_t count=0;
    int max_degree=0;

    void check(const Field& field) {
        auto key=std::make_pair(field.q,field.tail);
        if (!tested.count(key)) {
            require(field.irreducible(),"reducible polynomial");
            tested.insert(key);
        }
    }

    void row(View line) {
        std::vector<View> f;
        while (true) {
            auto end=line.find(',');
            f.push_back(line.substr(0,end));
            if (end==View::npos) break;
            line.remove_prefix(end+1);
        }
        require(f.size()>=7,"too few fields");
        Word P=integer(f[0],10),Q=integer(f[1],10);
        require(P>=3 && P<=31 && (P==9 || prime(int(P))),
                "small factor degree must be an odd prime up to 31 or 9");
        require(Q>=3 && Q<=64*max_words && Q%2 && prime(int(Q)),
                "large factor degree must be an odd prime up to 2047");
        int p=int(P), q=int(Q);
        require(std::gcd(p,q)==1,"tensor degrees are not coprime");
        require(f.size()==std::size_t(7+2*p),"incorrect coefficient count");
        Word b=integer(f[2],10),c=integer(f[3],10);
        require(b>0 && c>0 && b!=c && b<P*Q && c<P*Q,
                "the three positions must be distinct and in range");
        Field small(p,integer(f[4],10)),large(q,integer(f[5],10));
        check(small);
        check(large);
        (void)integer(f[6],10); // Optional search information, not part of the proof.
        Tensor field(large,p,small.tail);
        Element u(p),z(p);
        for (int i=0;i<p;++i) {
            u[i]=large.decode(f[7+i]);
            z[i]=large.decode(f[7+p+i]);
        }
        Element binary(p);
        require(u!=binary,"direction u is zero");
        binary[0][0]=1;
        require(u!=binary,"direction u is one");
        auto first=field.derivative(z,int(b),int(c));
        field.add(z,u);
        auto second=field.derivative(z,int(b),int(c));
        require(first==second,"derivatives at z and z+u differ");
        ++count;
        max_degree=std::max(max_degree,p*q);
    }

    void file(std::istream& in, const std::string& label) {
        std::string line;
        std::size_t number=0;
        auto before=count;
        while (std::getline(in,line)) {
            ++number;
            if (!line.empty() && line.back()=='\r') line.pop_back();
            if (number==1 && line.starts_with("p,q,b,c,")) continue;
            try {
                row(line);
            } catch (const std::exception& e) {
                auto prefix=line.substr(0, std::min<std::size_t>(line.size(),50));
                throw std::runtime_error(label+" line "+std::to_string(number)+
                    " ["+prefix+"]: "+e.what());
            }
        }
        require(in.eof() && !in.bad(),"input read failure");
        require(count>before,"no certificates in file");
    }
};
} // namespace

int main(int argc,char** argv) {
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);
    try {
        Verifier verifier;
        if (argc==1) verifier.file(std::cin,"stdin");
        for (int i=1;i<argc;++i) {
            std::ifstream in(argv[i]);
            if (!in) throw std::runtime_error("cannot open "+std::string(argv[i]));
            verifier.file(in,argv[i]);
        }
        std::cout<<"Verified "<<verifier.count<<" collisions, "
                 <<verifier.tested.size()<<" irreducible polynomials, largest degree "
                 <<verifier.max_degree<<".\n";
        return 0;
    } catch (const std::exception& e) {
        std::cerr<<"Verification failed: "<<e.what()<<"\n";
        return 1;
    }
}
