// g++ -std=c++17 -O3 -Wall -Wextra independent.cpp -o build/independent
// python3 -B verify.py --limits | build/independent
// python3 -B verify.py --band | build/independent --band
// In band mode stdout is the residual prime-grid list for exact.py.
// Input n p H followed by H cutoffs in units 2^-25 per row.
// The producer certifies the formula for each cutoff. Here we verify
// the continuous cover and prime factors for the supplied cutoffs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

using I = std::int64_t;
constexpr int depth = 30;
constexpr I unit = I(1) << depth;
constexpr I period = 2 * unit;  // computations at doubled midpoints
constexpr I scale = period >> 25;
constexpr int cap = 65536;
// Each midpoint numerator is < 2*unit. The largest test argument is
// h*(A+B+C) < 6 * 2^30 * 2^16 < 2^49. All scaled radii are < period.
// Inputs n,p are used only in comparisons. The cube count is diagnostic.

struct Test { I h, radius; };

// In units of 1/period, m is an interval midpoint and r its half-width.
// Distance to the nearest integer is 1-Lipschitz. Thus distance(m)+r < T
// proves the strict bound over the entire closed interval.
inline I distance_to_zero(I m) {
    I t = m & (period - 1);
    return std::min(t, period - t);
}

constexpr int grid_depth = 14;
constexpr I lo = 4500, hi = 5100;
static_assert(hi < (I(1) << grid_depth));

bool prime(I n) {
    for (I d = 2; d*d <= n; ++d)
        if (n % d == 0) return false;
    return n >= 2;
}

struct Cover {
    std::vector<I> primes;
    std::uint64_t leaves = 0, points = 0, residuals = 0;
    std::vector<Test> grid_tests;

    // The common dyadic cutoff at n=4500 is still valid at each
    // larger grid denominator by monotonicity for fixed h. Check all
    // six distances again at the grid point, without box slack.
    bool covered_point(I n, I x, I y, I z) const {
        for (auto [h,T] : grid_tests) {
            auto close = [=](I d) {
                I r = h*d % n;
                return period * std::min(r, n-r) < n*T;
            };
            if (close(x) && close(y) && close(z) &&
                close(x+y) && close(y+z) && close(x+y+z)) return true;
        }
        return false;
    }

    // The width of the closed interval in grid units is n/2^14 < 1.
    // Return its unique integer, or -1 when the interval is empty.
    // The grid products are < 2^44.
    static I single(I n, I a, I w) {
        I x = (n*a + unit - 1)/unit;
        return x*unit <= n*(a+w) ? x : -1;
    }

    void visit_grids(I a, I b, I c, I w) {
        ++leaves;
        for (I n : primes) {
            I x = single(n, a, w);
            if (x <= 0) continue;
            I y = single(n, b, w);
            if (y <= 0) continue;
            I z = single(n, c, w);
            // Positive gaps guarantee distinct points. Preserve all ties
            // in the symmetry cuts, including ties for the largest gap.
            if (z < x || x+y+z+std::max({x,y,z}) > n) continue;
            ++points;
            if (covered_point(n,x,y,z)) continue;
            std::cout << n << ' ' << x << ' ' << x+y << ' ' << x+y+z << '\n';
            ++residuals;
        }
    }

    std::array<std::vector<Test>, depth + 1> tests;
    std::uint64_t boxes = 0;
    int deepest = 0;

    void add(I h, I cutoff) {
        I T = scale * cutoff;
        if (!primes.empty()) grid_tests.push_back({h, T});
        for (int k = 0; k <= depth; ++k)
            if (3 * h * (unit >> k) < T)
                tests[k].push_back({h, T});
    }

    // Translation and reflection before multiplying by h become an
    // isometry afterward. Translate the end of a largest gap to zero.
    // Reversing the order (and translating again if necessary) permits
    // a <= c for the three successive gaps a,b,c. The final gap
    // 1-a-b-c is at least each of a,b,c. Check closed dyadic cubes.
    bool prove(I a, I b, I c, int k = 0) {
        I w = unit >> k;
        if (a > c + w || a + b + c + std::max({a,b,c}) > unit)
            return true;
        ++boxes;
        deepest = std::max(deepest, k);
        I A = 2*a + w, B = 2*b + w, C = 2*c + w;
        // Differences of the four points are the six contiguous sums
        // of gaps. Write t = T/period <= 1/3 on the unit circle.
        // If all pair distances are < t, lift the points to (-t,t)
        // about zero. If the extreme lifts span >= t, their difference
        // lies in [t,1-t], contradicting the pair condition. This gives
        // one containing arc of width strictly below t.
        for (auto [h,T] : tests[k]) {
            I r = h*w;
            if (distance_to_zero(h*(A+B+C)) >= T - 3*r) continue;
            if (distance_to_zero(h*(A+B)) >= T - 2*r) continue;
            if (distance_to_zero(h*(B+C)) >= T - 2*r) continue;
            if (distance_to_zero(h*A) < T-r &&
                distance_to_zero(h*B) < T-r &&
                distance_to_zero(h*C) < T-r)
                return true;
        }
        if (k == grid_depth && !primes.empty()) {
            visit_grids(a,b,c,w);
            return true;
        }
        if (k == depth) {
            std::cerr << "unresolved gap cube, lower numerators "
                      << a << ' ' << b << ' ' << c << " over " << unit << '\n';
            return false;
        }
        for (I da : {I(0),w/2})
            for (I db : {I(0),w/2})
                for (I dc : {I(0),w/2})
                    if (!prove(a+da, b+db, c+dc, k+1)) return false;
        return true;
    }
};

// A prime divisor >= p invalidates a positive cutoff. Trial division
// also works when p itself is composite.
bool allowed(I h, I p) {
    for (I d = 2; d*d <= h; ++d) {
        if (h % d != 0) continue;
        if (d >= p) return false;
        do { h /= d; } while (h % d == 0);
    }
    return h == 1 || h < p;
}

int main(int argc, char** argv) {
    bool band = argc == 2 && std::string(argv[1]) == "--band";
    if (!band && argc != 1) {
        std::cerr << "usage: independent [--band]\n";
        return 2;
    }
    std::string row;
    bool any = false;
    while (std::getline(std::cin, row)) {
        std::istringstream in(row);
        I n, p, H;
        if (!(in >> n >> p >> H) || n <= 0 || p < 2 || H <= 0 || H >= n || H > cap) {
            std::cerr << "bad header\n";
            return 2;
        }
        Cover cover;
        if (band) {
            if (any || n != lo || p != lo || H != 560) {
                std::cerr << "expected one 4500 4500 560 row\n";
                return 2;
            }
            for (I q = lo; q < hi; ++q)
                if (prime(q)) cover.primes.push_back(q);
            if (cover.primes.size() != 71) return 2;
        }
        for (I h = 1; h <= H; ++h) {
            I cutoff;
            if (!(in >> cutoff) || cutoff < 0 || cutoff > (I(1)<<25)/3 ||
                (cutoff && !allowed(h,p))) {
                std::cerr << "bad cutoff for h=" << h << '\n';
                return 2;
            }
            if (cutoff) cover.add(h, cutoff);
        }
        if (!(in >> std::ws).eof()) {
            std::cerr << "extra input\n";
            return 2;
        }
        if (!cover.prove(0,0,0)) return 1;
        if (band)
            std::cerr << cover.boxes << " cubes, " << cover.leaves
                      << " unresolved cubes, " << cover.primes.size()
                      << " grids, " << cover.points << " points, "
                      << cover.residuals << " candidates\n";
        else
            std::cout << n << ' ' << p << ' ' << H << " covered, "
                      << cover.boxes << " cubes, depth " << cover.deepest << std::endl;
        any = true;
    }
    std::cout.flush();
    return (!any || std::cin.bad() || !std::cout) ? 2 : 0;
}
