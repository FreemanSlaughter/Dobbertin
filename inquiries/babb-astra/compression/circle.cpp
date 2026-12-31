// Exact box cover in three coordinates. See README.md.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>
#ifdef NDEBUG
#error Assertions required
#endif

using I = std::int64_t;
constexpr I D = I(1) << 25;
struct Multiplier { I h, limit; };
struct Cover {
    std::vector<Multiplier> choices;
    I boxes = 0, deepest = 0, largest = 0, leaves = 0, points = 0;
    std::vector<I> degrees;
    std::vector<std::vector<I>> sizes;
    static I centered(I r) {
        // All arguments are nonnegative.
        return (r+D/2)%D-D/2;
    }

    // This routine is used only when covering a finite union of grids.
    bool grid(I x, I y, I z, I w) {
        ++leaves;
        for (std::size_t i=0; i<degrees.size(); ++i) {
            I n=degrees[i];
            assert(n*w < D);
            I a = (n*x+D-1)/D, b = (n*y+D-1)/D, c = (n*z+D-1)/D;
            if (D*a>n*(x+w) || D*b>n*(y+w) || D*c>n*(z+w)) continue;
            if (a<=0 || a>=b || b>=c || c>=n) continue;
            if (std::max({a,b-a,c-b})>n-c || a>c-b) continue;
            ++points;
            bool found = false;
            for (I h=1; h<I(sizes[i].size()); ++h) {
                auto lift = [n,h](I r) { return (h*r+n/2)%n-n/2; };
                I u=lift(a), v=lift(b), r=lift(c);
                I span=std::max({I(0),u,v,r})-std::min({I(0),u,v,r});
                if (span <= sizes[i][h]) {
                    found = true;
                    break;
                }
            }
            if (!found) {
                std::cout<<"candidate "<<n<<" "<<a<<" "<<b<<" "<<c<<"\n";
            }
        }
        return true;
    }

    bool cover(I x, I y, I z, I w, int depth) {
        // The wrap gap is largest and the first gap is at most the third.
        if (x>y+w || y>z+w || x+z>D || y+z>D+x+w || 2*z>D+y+w || x+y>z+w)
            return true;
        ++boxes;
        deepest=std::max<I>(deepest,depth);
        for (auto [h,limit] : choices) {
            I width=h*w;
            if (width>=limit) break; // choices have decreasing thresholds
            I a=centered(h*x);
            if (a<=-limit || a+width>=limit) continue;
            I b=centered(h*y);
            if (b<=-limit || b+width>=limit) continue;
            I c=centered(h*z);
            if (c<=-limit || c+width>=limit) continue;
            if (std::max({a,b,c})+width-std::min({a,b,c})<limit) {
                largest=std::max(largest,h);
                return true;
            }
        }
        if (!degrees.empty() && depth==14) return grid(x,y,z,w);
        if (w==1) return false;
        w/=2;
        for (int i=0; i<8; ++i)
            if (!cover(x+(i&1)*w,y+((i>>1)&1)*w,z+(i>>2)*w,w,depth+1)) return false;
        return true;
    }
};

int main() {
    I n,p,cap,count;
    while (std::cin>>n>>p>>cap>>count) {
        assert(0<n && n<10000000 && 0<cap && cap<n && cap<1000 && count>=0);
        Cover c;
        while (count--) {
            I d;
            std::cin>>d;
            assert(d>=n && d<16384);
            c.degrees.push_back(d);
            std::vector<I> row(cap+1);
            for (I h=1; h<=cap; ++h) {
                std::cin>>row[h];
                assert(std::cin && row[h]*4<d);
            }
            c.sizes.push_back(row);
        }
        for (I h=1; h<=cap; ++h) {
            I value;
            std::cin>>value;
            assert(std::cin && 0<=value && value<D/4);
            if (!value) continue;
            assert(c.choices.empty() || c.choices.back().limit>=value);
            c.choices.push_back({h,value});
        }
        if (!std::cin || !c.cover(0,0,0,D,0)) return 1;
        std::cout<<n<<" "<<p<<" "<<c.degrees.size()<<" "<<c.boxes<<" "
                 <<c.deepest<<" "<<c.largest<<" "<<c.leaves<<" "<<c.points<<std::endl;
    }
}
