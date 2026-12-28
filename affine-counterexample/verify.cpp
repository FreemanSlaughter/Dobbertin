// Recompute the two exact-support histograms in the four-term example.
// c++ -O3 -std=c++20 verify.cpp -o /tmp/verify-four && /tmp/verify-four
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <vector>

using std::uint32_t;
using std::uint64_t;
constexpr int n = 17;
constexpr uint32_t q = 1u << n;
constexpr uint32_t m = q - 1;
constexpr uint32_t modulus = q | 9; // T^17 + T^3 + 1.
using Hist = std::array<uint64_t, n+1>;

void require(bool ok) {
    if (!ok) std::abort();
}

// Indices are reduced modulo m. The table is repeated to save a remainder
// operation inside the histogram loop.
std::vector<uint32_t> power(2*m);

void init_field() {
    std::vector<bool> seen(q);
    uint32_t x=1;
    for (uint32_t i=0;i<m;++i) {
        require(x!=0 && x<q && !seen[x]);
        seen[x]=true;
        power[i]=power[i+m]=x;
        x <<= 1;
        if (x & q) x ^= modulus;
    }
    require(x==1);
    // Every nonzero residue is a power of T, and hence is invertible.
}

// For x=T^j, write B=x^(2^b-2^c), A=x^(1-2^c)+x^(2^a-2^c).
// The polynomial kills x if and only if w = A + z B.
Hist scan(int a,int b,int c) {
    std::vector<uint32_t> A(m,q);
    for (uint64_t j=0;j<m;++j) {
        uint32_t i=j*(m+(1u<<b)-(1u<<c)) % m;
        require(A[i]==q);
        A[i]=power[j*(m+1-(1u<<c))%m]
             ^power[j*(m+(1u<<a)-(1u<<c))%m];
    }
    std::vector<uint32_t> count(q);
    Hist hist{};
    uint32_t tested=0;
    std::vector<bool> visited(m);
    for (uint32_t k=0;k<m;++k) {
        if (visited[k]) continue;
        uint32_t orbit=0;
        for (uint32_t j=k;!visited[j];j=(2*j)%m) {
            visited[j]=true;
            ++orbit;
        }
        require(orbit==(k?17u:1u));
        tested+=orbit;
        std::fill(count.begin(),count.end(),0);
        for (uint32_t i=0;i<m;++i)
            ++count[A[i]^power[k+i]];
        for (uint32_t w=1;w<q;++w) {
            uint32_t roots=1+count[w];
            require(std::has_single_bit(roots));
            hist[std::countr_zero(roots)]+=orbit;
        }
    }
    require(tested==m);
    uint64_t total=0;
    for (uint64_t x:hist) total+=x;
    require(total==uint64_t(m)*m);
    return hist;
}

#ifndef LIBRARY_ONLY
int main() {
    init_field();
    Hist S = scan(2,5,13), U = scan(1,3,7);
    require(S==Hist{4961169976,9922788430,2204817958,90031405,797759,1496,17});
    require(U==Hist{4961313592,9922519150,2204973950,89999785,798813,1751});
    std::cout << "dimension,normalized_S,normalized_U\n";
    for (int i=0;i<=n;i++) std::cout<<i<<","<<S[i]<<","<<U[i]<<"\n";
}
#endif
