// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// g++ -O3 -std=c++20 final37.cpp -o final37
// ./final37 unresolved.txt collisions.csv > survivors.txt
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <numeric>
#include <string>
#include <string_view>
#include <unordered_set>
#include <vector>

using U = std::uint64_t;
constexpr U M = (U(1) << 37) - 1;
void require(bool ok, const char* reason) {
    if (!ok) {
        std::cerr << "final37: " << reason << '\n';
        std::exit(2);
    }
}

// Polynomial coordinates modulo T^37 + T^5 + T^4 + T^3 + T^2 + T + 1.
U multiply(U a, U b) {
    U z = 0;
    while (b) {
        if (b & 1) z ^= a;
        b >>= 1;
        a <<= 1;
        if (a > M) a ^= (M + 1) | 63;
    }
    return z;
}
U power(U a, U d) {
    U z = 1;
    while (d) {
        if (d & 1) z = multiply(z, a);
        d >>= 1;
        a = multiply(a, a);
    }
    return z;
}
U derivative(U x, U d) {
    return power(x, d) ^ power(x ^ 1, d);
}

U field(std::string_view& line, bool last) {
    U x = 0;
    const char *start = line.data(), *end = start + line.size();
    auto [next, ec] = std::from_chars(start, end, x, 10);
    require(ec == std::errc{}, "invalid decimal field");
    if (last) {
        require(next == end, "trailing characters");
    } else {
        require(next != end && *next == ',', "expected a comma");
        line.remove_prefix(next - start + 1);
    }
    return x;
}

int main(int argc, char** argv) {
    require(argc == 3, "usage: final37 unresolved.txt collisions.csv");
    std::ifstream pending(argv[1], std::ios::binary), records(argv[2], std::ios::binary);
    require(pending.is_open() && records.is_open(), "cannot open input");
    require(power(2, M) == 1, "field order");
    for (U p : {223, 616318177})
        require(power(2, M/p) != 1, "generator order");

    std::vector<U> exponents, missing;
    std::unordered_set<U> seen;
    std::string line;
    while (std::getline(pending, line)) {
        std::string_view rest(line);
        U d = field(rest, true);
        require(d > 0 && d < M && std::gcd(d, M) == 1, "invalid exponent");
        require(seen.insert(d).second, "duplicate unresolved exponent");
        exponents.push_back(d);
    }
    require(pending.eof() && !pending.bad(), "error reading exponent list");

    // CSV exponents must form a subsequence of the duplicate-free input.
    std::size_t pos = 0;
    while (std::getline(records, line)) {
        std::string_view rest(line);
        U d = field(rest, false);
        U x = field(rest, false);
        U y = field(rest, true);
        while (pos < exponents.size() && exponents[pos] != d)
            missing.push_back(exponents[pos++]);
        require(pos < exponents.size(), "unknown, repeated or out-of-order record");
        ++pos;
        require(x <= M && y <= M && (x ^ y) > 1, "invalid derivative pairs");
        require(derivative(x, d) == derivative(y, d), "false derivative equality");
    }
    require(records.eof() && !records.bad(), "error reading collision records");
    while (pos < exponents.size()) missing.push_back(exponents[pos++]);
    for (U d : missing) std::cout << d << '\n';
    std::cout.flush();
    require(bool(std::cout), "output error");
    std::cerr << "unresolved " << exponents.size()
              << " collisions " << exponents.size() - missing.size()
              << " missing " << missing.size() << '\n';
}
