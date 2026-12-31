// Direct closed-interval cover by the first 98 positive multiples.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <stdexcept>

using I = std::int64_t;
struct Count {
    I visited=0, discarded=0, accepted=0, split=0;
};
std::array<Count,15> profile;
std::array<I,99> witnesses;

void visit(I x,I y,I z,int depth) {
    if(depth>=int(profile.size())) throw std::runtime_error("open box");
    auto& row=profile[depth];
    ++row.visited;
    I n=I(1)<<depth;
    if(x>y+1||y>z+1||4*z>3*n||x+z>n||y+z-x>n+1||
       2*z-y>n+1||x+y>z+1) {
        ++row.discarded;
        return;
    }
    for(I h=1;h<=98;++h) {
        auto center=[&](I i){return (h*(2*i+1)+n)%(2*n)-n;};
        I a=center(x),b=center(y),c=center(z);
        I lo=std::min({I(0),a-h,b-h,c-h});
        I hi=std::max({I(0),a+h,b+h,c+h});
        if(1000*(hi-lo)<498*n) {
            ++row.accepted;
            ++witnesses[h];
            return;
        }
    }
    ++row.split;
    for(int i=0;i<8;++i)
        visit(2*x+i/4,2*y+i/2%2,2*z+i%2,depth+1);
}

int main() {
    visit(0,0,0,0);
    std::cout<<"depth,visited,outside,accepted,subdivided\n";
    for(unsigned i=0;i<profile.size();++i) {
        const Count& r=profile[i];
        std::cout<<i<<','<<r.visited<<','<<r.discarded<<','
                 <<r.accepted<<','<<r.split<<'\n';
    }
    std::cerr<<"multiplier,first_witness_boxes\n";
    for(int h=1;h<=98;++h)
        std::cerr<<h<<','<<witnesses[h]<<'\n';
}
