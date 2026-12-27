// The two general filters and the normalization are shared with pairs/three.md.
#ifdef NDEBUG
#error This proof needs assertions.
#endif
#define main pairs_main_not_used
#include "../pairs/three.cpp"
#undef main
#include <set>

int classification(const Four& p, int absent) {
    V counts{};
    for(int i:id) ++counts[p[i][i]];
    int single = -1;
    for(int i:id) if(counts[p[i][i]]==1) single=i;
    assert(single>=0);
    // Relative maps between placements sharing the same source apex.
    set<V> g{id};
    for(int i:id) for(int j:id)
        if(i!=single && j!=single) g.insert(compose(inv(p[j]), p[i]));
    for(;;){
        set<V> h=g;
        for(V x:g) for(V y:g) h.insert(compose(x,y));
        if(h==g) break;
        g=h;
    }
    if(g.size()==3) {
        for(V x:g) assert(x[single]==single);
        return 1;
    }
    if(g.size()==4) {
        bool regular=true, cyclic=false;
        for(V x:g) if(x!=id){
            for(int i:id) if(x[i]==i) regular=false;
            if(compose(x,x)!=id) cyclic=true;
        }
        if(regular) return cyclic?3:2;
    }
    set<pair<int,int>> points;
    for(int i:id) for(int j:id) if(i!=j && p[j][i]==absent)
        for(int k:id) for(int l:id)
            if(k!=l && p[k][k]==p[i][i] && p[k][l]==p[i][j] && p[l][k]!=absent)
                points.emplace(i,j);
    if(exceptions==2) {
        int v=0;
        for(auto [i,j]:points) v+=i<2 || j<2;
        if(v>=2) return 4;
    }
    for(auto [i,j]:points) for(auto [k,l]:points)
        if(i!=k && i!=l && j!=k && j!=l) return 5;
    if(exceptions==1 && points.count({0,2}) && points.count({2,1})
                     && points.count({2,3})) return 6;
    return 0;
}

int main() {
    V h=id;
    do { S.push_back(h); } while(next_permutation(h.begin(),h.end()));
    bool ok=true;
    cout<<"b total canonical faces samples C3 V4 C4 two_tips opposite three_points left\n";
    for(exceptions=1;exceptions<=2;exceptions++){
        vector<Test> tests;
        for(int n=3;n<=10;n++) tests.emplace_back(n,min(4,n));
        int total=0, unique=0, cycles=0, survivors=0;
        int counts[7]{};
        for(V a:S) for(V b:S) for(V c:S) {
            Four p{id,a,b,c};
            V used{};
            for(int j:id) ++used[p[j][j]];
            if(num_labels(p)!=2 || used[0]==2) continue;
            ++total;
            if(!canonical(p)) continue;
            ++unique;
            if(!cycle_filter(p)) continue;
            ++cycles;
            for(int absent:id) if(!used[absent]){
                bool possible=false;
                for(const auto&t:tests) if(t.possible(p,absent)){
                    possible=true; break;
                }
                if(!possible) continue;
                ++survivors;
                ++counts[classification(p,absent)];
            }
        }
        cout<<exceptions<<" "<<total<<" "<<unique<<" "<<cycles<<" "<<survivors;
        for(int i=1;i<=6;i++) cout<<" "<<counts[i];
        cout<<" "<<counts[0]<<endl;
        if(counts[0]) ok=false;
    }
    cout<<(ok?"PASS":"UNRESOLVED")<<endl;
    return ok?0:1;
}
