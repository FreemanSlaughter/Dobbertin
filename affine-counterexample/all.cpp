// Compile with c++ -O3 -std=c++20 -fopenmp all.cpp -o /tmp/check-all
#define LIBRARY_ONLY
#include "verify.cpp"

int main() {
    init_field();
    int a,b,c;
    std::vector<std::array<int,3>> jobs;
    while(std::cin>>a>>b>>c){
        require(0<a && a<b && b<c && c<n);
        jobs.push_back({a,b,c});
    }
    std::vector<Hist> values(jobs.size());
    #pragma omp parallel for schedule(dynamic)
    for(int j=0;j<int(jobs.size());j++){
        auto [a,b,c]=jobs[j];
        values[j]=scan(a,b,c);
    }
    for(int j=0;j<int(jobs.size());j++){
        auto [a,b,c]=jobs[j];
        std::cout<<a<<" "<<b<<" "<<c;
        for(auto value:values[j])std::cout<<" "<<value;
        std::cout<<"\n";
    }
}
