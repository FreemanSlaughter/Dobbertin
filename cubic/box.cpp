// Freeman Slaughter, University of South Florida, fslaughter@usf.edu
// Print the original order-three box, one nonstandard class up to inversion per row.
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#define main higher_main
#include "../higher/verify.cpp"
#undef main
#pragma GCC diagnostic pop
int main() {
    N = 3;
    census(8,24);
    assert(pairs_.size()==993908);
    for (const auto& row : pairs_) {
        const auto& v=row.v;
        printf("%d,%d,%d,%d\n", v[0],v[1],v[2],v[3]);
    }
}
