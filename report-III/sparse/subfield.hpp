struct Witness {
    int m;
    U p,x,y;
};
Witness small(U d,int n){
    for(auto [m,p]:{std::pair{3,3}, {5,5},{7,3},{9,3},{13,27},{15,3}}){
        if(n%m)continue;
        int q=1<<m;
        auto mul=[&](U a, U b){
            U t=prod(a,b);
            while(t>=U(q))t=(t&(q-1))^U(prod(t>>m,p));
            return t;
        };
        auto power=[&](U x){
            U y=1;
            for(U j=1+(d-1)%(q-1);j;j>>=1){
                if(j&1)y=mul(x,y);
                x=mul(x,x);
            }
            return y;
        };
        std::vector<int> seen(q,-1);
        for(int x=0;x<q;x+=2){
            U b=power(x)^power(x+1);
            if(seen[b]>=0)return {m,U(p),U(seen[b]),U(x)};
            seen[b]=x;
        }
    }
    return {0,0,0,0};
}
