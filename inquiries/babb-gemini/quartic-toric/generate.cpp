// Generate the two Euclidean mixed-volume sums from a regular subdivision.
// Compile with assertions enabled and a C++20 compiler supporting __int128.
#include <algorithm>
#include <array>
#include <bit>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <limits>
#include <random>
#include <utility>
#include <vector>

#ifdef NDEBUG
#error Compile with assertions enabled.
#endif

using I = std::int64_t;
using U = std::uint64_t;
using Wide = __int128_t;

constexpr int ell = 7, s = 5, rank_m = 3*ell, free_m = 5*ell;
constexpr U bit(int i) { return U(1) << i; }

struct VertexSet {
    // A basis is its nonempty 56-bit mask. Hash collisions use full comparisons.
    static constexpr U size = bit(25);
    std::vector<U> table = std::vector<U>(size);
    U count = 0;

    bool insert(U mask) {
        assert(mask && count < size);
        U i = (mask * 0x9e3779b97f4a7c15ULL) >> (64-25);
        while (table[i]) {
            if (table[i] == mask) return false;
            i = (i+1) & (size-1);
        }
        table[i] = mask;
        ++count;
        return true;
    }
};

struct Dictionary {
    // Keep just the nonbasic columns of the determinant-scaled dictionary.
    int basic[rank_m]{}, other[free_m]{};
    I a[rank_m][free_m]{}, rhs[rank_m]{};
    I det = 1;
    U mask = 0;

    Dictionary() {
        for (int i=0; i<4*ell; ++i) other[i] = i;
        for (int i=0; i<ell; ++i) {
            other[4*ell+i] = 4*ell+4*i+3;
            for (int c=0; c<3; ++c) {
                int r = 3*i+c;
                basic[r] = 4*ell+4*i+c;
                mask |= bit(basic[r]);
                a[r][4*ell+i] = -1;
                for (int j=i; j<i+4; ++j) {
                    I w = I(1) << (j*s/ell - i*s/ell);
                    a[r][4*(j%ell)+c] = -w;
                    a[r][4*(j%ell)+3] = w;
                }
            }
        }
        // Replace the color-zero T columns by color-zero S columns.
        for (int i=0; i<ell; ++i) pivot(3*i, 4*i, false);
        if (det < 0) {
            det = -det;
            for (auto &row : a) for (auto &c : row) c = -c;
        }
        assert(det == 33825);
        std::mt19937_64 rng(343);
        for (I &v : rhs) v = det * I(1 + rng()%100000007);
    }

    U adjacent(int i, int j) const {
        return mask ^ bit(basic[i]) ^ bit(other[j]);
    }

    void pivot(int i, int j, bool moving=true) {
        I next = a[i][j];
        assert(moving ? next > 0 : next != 0);
        for (int r=0; r<rank_m; ++r) if (r != i) {
            I f = a[r][j];
            if (!f && det == next) continue;
            Wide z = (Wide(next)*rhs[r]-Wide(f)*rhs[i])/det;
            assert(!moving || (z > 0 && z <= std::numeric_limits<I>::max()));
            rhs[r] = I(z);
            for (int k=0; k<free_m; ++k)
                a[r][k] = I((Wide(next)*a[r][k]-Wide(f)*a[i][k])/det);
            a[r][j] = -f;
        }
        a[i][j] = det;
        det = next;
        mask = adjacent(i,j);
        std::swap(basic[i], other[j]);
    }

    int leaving(int j) const {
        if (std::popcount((mask >> (other[j] & ~3)) & 15) >= 2)
            return -1;
        int i = -1;
        bool tie = false;
        for (int k=0; k<rank_m; ++k) if (a[k][j] > 0) {
            if (i < 0) { i = k; continue; }
            Wide x = Wide(rhs[k])*a[i][j], y = Wide(rhs[i])*a[k][j];
            if (x < y) { i = k; tie = false; }
            else if (x == y) tie = true;
        }
        assert(!tie);
        return i;
    }

    int weight() const {
        int value = 1;
        for (int k=0; k<2*ell; ++k) {
            int m = std::popcount((mask >> (4*k)) & 15);
            assert(m <= 2);
            if (k < ell) value *= 3-m;
        }
        return value;
    }
};

int main() {
    Dictionary tab;
    VertexSet visited;
    std::vector<std::pair<std::uint8_t, std::uint8_t>> stack;
    Wide total = 0, uncut = 0;
    bool first = visited.insert(tab.mask);
    assert(first);
    int j = 0;
    for (;;) {
        if (j == 0) {
            total += Wide(tab.det)*tab.weight();
            uncut += tab.det;
        }
        for (; j<free_m; ++j) {
            int i = tab.leaving(j);
            if (i >= 0 && visited.insert(tab.adjacent(i,j))) {
                stack.emplace_back(i,j);
                tab.pivot(i,j);
                break;
            }
        }
        if (j != free_m) {
            j = 0;
        } else {
            if (stack.empty()) break;
            auto [r,c] = stack.back();
            stack.pop_back();
            tab.pivot(r,c);
            j = c+1;
        }
    }
    assert(total > 0 && total <= std::numeric_limits<I>::max());
    assert(uncut > 0 && uncut <= std::numeric_limits<I>::max());
    std::cerr << visited.count << " mixed vertices\n";
    std::cout << "n,t,ell,s,bound,uncut\n"
              << "89,12,7,5," << I(total) << ',' << I(uncut) << '\n';
}
