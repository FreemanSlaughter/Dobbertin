// Find conjugate collisions over quadratic extensions by binary elimination.
// The independent verifier checks the derivative in the extension itself.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <stdexcept>
#include <string>
#include <boost/multiprecision/cpp_int.hpp>
using Wide = boost::multiprecision::uint256_t;
constexpr int bound = 135;

int index_of_top_bit(__uint128_t x) {
    assert(x);
    const auto hi = static_cast<std::uint64_t>(x >> 64);
    return hi ? 127 - std::countl_zero(hi)
              : 63 - std::countl_zero(static_cast<std::uint64_t>(x));
}

int index_of_top_bit(const Wide& x) {
    return static_cast<int>(boost::multiprecision::msb(x));
}

template<typename Word>
std::string hex_code(Word x) {
    std::string s;
    do {
        s += "0123456789abcdef"[static_cast<unsigned>(x & 15)];
        x >>= 4;
    } while (x);
    std::reverse(s.begin(), s.end());
    return s;
}

template<typename Word>
Word gcd_poly(Word x, Word y) {
    while (x && y) {
        if (x < y) std::swap(x,y);
        x ^= y << (index_of_top_bit(x) - index_of_top_bit(y));
    }
    return x | y;
}

template<typename Word>
struct Field {
    const int h;
    const Word q;
    Word f;
    std::array<int,bound> trace{};
    std::array<Word,bound> basis{}, linear{};

    Word mul(Word x, Word y) const {
        Word v = 0;
        while (y) {
            if (y & 1) v ^= x;
            x <<= 1;
            if (x & q) x ^= f;
            y >>= 1;
        }
        return v;
    }
    Word sq(Word x) const {return mul(x,x);}

    bool irreducible() const {
        Word z = 2;
        for (int i=1; i<=h; ++i) {
            z = sq(z);
            if (i<h && h%i==0 && gcd_poly(z ^ 2,f)!=1) return false;
        }
        return z==2;
    }
    explicit Field(int degree):h(degree), q(Word(1)<<h), f(q|1) {
        assert(h>=2 && h<=bound);
        while (!irreducible()) f += 2;
        for (int i=0; i<h; ++i) {
            Word z = Word(1) << i;
            basis[i] = z;
            Word t = z;
            for (int j=1; j<h; ++j) {
                z = sq(z);
                t ^= z;
            }
            assert(t <= 1);
            trace[i] = static_cast<int>(t);
        }
    }
    // Advance L_s(y) = y^2 + ... + y^(2^(s-1)) from s to s+2.
    void advance() {
        for (int k=0; k<2; ++k) {
            for (int i=0; i<h; ++i) {
                basis[i] = sq(basis[i]);
                linear[i] ^= basis[i];
            }
        }
    }
    Word eval(Word y) const {
        Word z = 0;
        for (int i=0; i<h; ++i)
            if ((y>>i)&1) z ^= linear[i];
        return z;
    }
    Word solve(Word t) const {
        const Word w=sq(t)^t, c=eval(w);
        std::array<Word,bound+1> pivot{}, source{};
        for (int i=0; i<h; ++i) {
            Word v = Word(1)<<i;
            Word u = mul(w,linear[i]) ^ mul(c,v) ^ (trace[i] ? q : 0);
            while (u) {
                int j=index_of_top_bit(u);
                if (!pivot[j]) {
                    pivot[j]=u;
                    source[j]=v;
                    break;
                }
                u ^= pivot[j];
                v ^= source[j];
            }
        }
        Word y = mul(c,w)^q, x=0;
        while (y) {
            int j = index_of_top_bit(y);
            if (!pivot[j]) return 0;
            y ^= pivot[j];
            x ^= source[j];
        }
        return x;
    }
    void generate(int s) const {
        uint64_t state = 0x885355f9719c7affULL;
        auto next = [&state]() {
            uint64_t x = (state += 0x9e3779b97f4a7c15ULL);
            x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
            x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
            return x ^ (x >> 31);
        };
        for (int j=1; j<=4096; ++j) {
            Word t = Word(j)<<1;
            if (j>256) {
                Word hi = next();
                t = ((hi<<64)|next()) & (q-2);
            }
            if (t>=q) break;
            if (!t) continue;
            Word u = solve(t);
            if (u) {
                const Word w=sq(t)^t;
                assert(mul(u,eval(u))==mul(u^w,eval(u^w)));
                std::cout << h << ',' << s << ',' << hex_code(f^q)
                          << ',' << hex_code(t) << ',' << hex_code(u) << '\n';
                return;
            }
        }
        throw std::runtime_error("No witness at h="+std::to_string(h)
                                 +", s="+std::to_string(s));
    }
};
template<typename Word>
void enumerate_fields(int start, int stop) {
    for (int h=start; h<=stop; ++h) {
        Field<Word> field(h);
        for (int s=1; s<2*h; s+=2, field.advance()) {
            if (h>=4*s || s==h || ((h==2 || h==4) && s==3)
                || (h>=4 && s==h+1) || (h%2==1 && s==2*h-1)) continue;
            field.generate(s);
        }
    }
}
int main() {
    std::cout << "h,s,tail,t,u\n";
    enumerate_fields<__uint128_t>(2, 127);
    enumerate_fields<Wide>(128, bound);
}
