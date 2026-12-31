// Optional deterministic search for the untwisted m = 5 triangle.
// The verifier checks the exhibited triple by direct binary arithmetic.
#include <array>
#include <cassert>
#include <iostream>
#include <utility>
#include <vector>

constexpr int n = 12;
constexpr int q = 1 << n;
constexpr int tail = 9;

int product(int x, int y) {
    int z = 0;
    while (x) {
        if (x & 1) z ^= y;
        x >>= 1;
        y <<= 1;
        if (y >= q) y ^= q | tail;
    }
    return z;
}

int main() {
    std::array<int, q> fifth{};
    for (int x = 0; x < q; ++x) {
        const int square = product(x, x);
        fifth[x] = product(product(square, square), x);
    }
    auto paired = [&](int x, int y) {
        return (product(fifth[x], fifth[y])
                ^ product(fifth[x ^ 1], fifth[y ^ 1])) == 1;
    };
    auto distinct = [&](int x, int y) {
        return fifth[x] != fifth[y] || fifth[x ^ 1] != fifth[y ^ 1];
    };
    std::array<std::vector<int>, q> neighbors;
    for (int i = 2; i < q; ++i) {
        for (int j = 2; j < i; ++j) {
            if (paired(i, j) && distinct(i, j)) {
                neighbors[i].push_back(j);
                neighbors[j].push_back(i);
            }
        }
    }
    for (int t = 2; t < q; ++t) {
        for (int u : neighbors[t]) {
            for (int z : neighbors[u]) {
                if (z == t || !paired(t, z)) continue;
                std::cout << "n,tail,t,u,z\n"
                          << n << ',' << tail << ',' << t << ',' << u << ',' << z << '\n';
                return 0;
            }
        }
    }
    return 1;
}
