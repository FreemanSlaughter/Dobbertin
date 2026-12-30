// Experimental cover. The threshold table still needs a lifting argument.
#include <algorithm>
#include <array>
#include <charconv>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <stdexcept>
#include <string_view>

using I = std::int64_t;
int HMAX, LIMIT;
struct Count {
  I visited = 0, discarded = 0, accepted = 0, split = 0;
};
std::array<Count, 19> profile;
std::array<I, 258> witnesses;

void visit(I x, I y, I z, int depth) {
  if (depth >= int(profile.size()))
    std::exit(1);
  auto &row = profile[depth];
  ++row.visited;
  I n = I(1) << depth;
  if (x > y + 1 || y > z + 1 || 4 * z > 3 * n || x + z > n ||
      y + z - x > n + 1 || 2 * z - y > n + 1 || x + y > z + 1) {
    ++row.discarded;
    return;
  }
  for (I h = 1; h <= HMAX; ++h) {
    bool usable = true;
    static int use[260] = {};
    if (use[h])
      usable = use[h] == 1;
    else
      for (int r = 3; r <= h; r += 2)
        if (h % r == 0) {
          int p = 3;
          while (r % p)
            p += 2;
          int M = (p == 3               ? 8500
                   : p == 5             ? 17500
                   : p == 7             ? 19208
                   : p == 11            ? 84700
                   : p == 13            ? 123032
                   : p == 17 || p == 19 ? 40000
                   : p <= 41            ? 500 * p
                                        : 180 * p);
          if (r * M > LIMIT)
            usable = false;
        }
    use[h] = usable ? 1 : 2;
    if (!usable)
      continue;
    auto center = [&](I i) { return (h * (2 * i + 1) + n) % (2 * n) - n; };
    I a = center(x), b = center(y), c = center(z);
    I lo = std::min({I(0), a - h, b - h, c - h});
    I hi = std::max({I(0), a + h, b + h, c + h});
    if (1000 * (hi - lo) < 498 * n) {
      ++row.accepted;
      ++witnesses[h];
      return;
    }
  }
  if (depth >= 18) {
    std::cerr << "Uncovered box " << x << " " << y << " " << z << std::endl;
    std::exit(2);
  }
  ++row.split;
  for (int i = 0; i < 8; ++i)
    visit(2 * x + i / 4, 2 * y + i / 2 % 2, 2 * z + i % 2, depth + 1);
}

bool integer(std::string_view s, int &x) {
  auto end = s.data() + s.size();
  auto r = std::from_chars(s.data(), end, x);
  return r.ec == std::errc{} && r.ptr == end;
}

int main(int argc, char **argv) {
  if (argc != 3 || !integer(argv[1], HMAX) || !integer(argv[2], LIMIT) ||
      HMAX < 1 || HMAX >= int(witnesses.size()) || LIMIT < 1)
    return 1;
  visit(0, 0, 0, 0);
  std::cout << "depth,visited,outside,accepted,subdivided\n";
  for (unsigned i = 0; i < profile.size(); ++i) {
    const Count &r = profile[i];
    std::cout << i << ',' << r.visited << ',' << r.discarded << ','
              << r.accepted << ',' << r.split << '\n';
  }
  std::cerr << "multiplier,first_witness_boxes\n";
  for (int h = 1; h <= HMAX; ++h)
    std::cerr << h << ',' << witnesses[h] << '\n';
}
