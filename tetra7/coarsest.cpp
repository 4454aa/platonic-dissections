// All placements on the denominator-14 grid beyond d=1,2.
// See coarsest.md. C++17, no external inputs or libraries.
#include <algorithm>
#include <array>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <vector>
using namespace std;

namespace {
using Four = array<int,4>;
using Seven = array<int,7>;
constexpr int n=11;
constexpr int cells=364; // binomial(n+3,3)
using State = array<signed char,cells>;

void require(bool good) {
    if (!good) throw logic_error("unexpected result");
}
vector<Four> blocks(int m) {
    vector<Four> out;
    for (int i=0;i<=m;++i) for (int j=0;j<=m-i;++j) for (int k=0;k<=m-i-j;++k)
        out.push_back({i,j,k,m-i-j-k});
    return out;
}
int id(const vector<Four>& v, const Four& x) {
    auto it=lower_bound(v.begin(),v.end(),x);
    return (it==v.end() || *it!=x) ? -1 : int(it-v.begin());
}
int first_index(int mask) {
    int i=0;
    while (!(mask & (1<<i))) ++i;
    return i;
}

struct Enumeration {
    int d;
    vector<Four> shifts,source;
    vector<array<int,24>> renamed;
    vector<array<array<int,cells>,24>> preimage;
    Seven loc{},order{},perm{};
    array<int,cells> supporters{};
    set<Seven> tested;
    int eligible=0;
    long long survivors=0;
    array<long long,7> steps{};

    explicit Enumeration(int distance): d(distance), shifts(blocks(d)), source(blocks(n-d)),
            renamed(shifts.size()),preimage(shifts.size()) {
        const auto target=blocks(n);
        require(target.size()==cells && source.size()<=cells);
        for (int s=0;s<int(shifts.size());++s) {
            Four p={0,1,2,3};
            int g=0;
            do {
                Four w{};
                for (int j=0;j<4;++j) w[p[j]]=shifts[s][j];
                renamed[s][g]=id(shifts,w);
                require(renamed[s][g]>=0);
                for (int t=0;t<cells;++t) {
                    for (int j=0;j<4;++j) w[j]=target[t][p[j]]-shifts[s][p[j]];
                    preimage[s][g][t]=id(source,w);
                }
                ++g;
            } while (next_permutation(p.begin(),p.end()));
            require(g==24);
        }
        for (int i=0;i<4;++i) {
            Four w{};
            w[i]=d;
            loc[i]=id(shifts,w);
            require(loc[i]>=0);
        }
    }

    // A state is 1 (certainly occupied), -1 (certainly empty), or
    // 0 (unresolved fraction anywhere in [0,1]). Each equation sums to one.
    bool propagate(State& state,int assigned) const {
        bool changed=true;
        while (changed) {
            changed=false;
            for (int t=0;t<cells;++t) {
                int ones=0,open=0,last=-1;
                int known=supporters[t]&assigned;
                for (int bits=known;bits;bits&=bits-1) {
                    int j=first_index(bits), y=preimage[loc[j]][perm[j]][t];
                    if (state[y]==0) {++open;last=y;}
                    if (state[y]==1) ++ones;
                }
                if (ones>=2) return false;
                if (ones && open) {
                    for (int bits=known;bits;bits&=bits-1) {
                        int j=first_index(bits), y=preimage[loc[j]][perm[j]][t];
                        if (!state[y]) {state[y]=-1;changed=true;}
                    }
                } else if (!ones && known==supporters[t]) {
                    if (!open) return false;
                    if (open==1) {state[last]=1;changed=true;}
                }
            }
            int low=0,high=0;
            for (int y=0;y<int(source.size());++y) {
                low+=(state[y]==1);
                high+=(state[y]!=-1);
            }
            if (low>cells/7 || high<cells/7) return false;
        }
        return true;
    }
    void choose_permutations(int depth,int assigned,const State& previous) {
        if (depth==7) {++survivors;return;}
        int j=order[depth];
        int start=0;
        for (int t=0;t<depth;++t) {
            int k=order[t];
            if (loc[k]==loc[j]) start=max(start,perm[k]+1);
        }
        // The first chosen permutation can be normalized to identity.
        for (int p=start;p<(depth ? 24:1);++p) {
            perm[j]=p;
            State next=previous;
            ++steps[depth];
            if (propagate(next,assigned|(1<<j)))
                choose_permutations(depth+1,assigned|(1<<j),next);
        }
    }
    void test_shifts() {
        // Each multiset of seven shifts is tested only once up to S_4.
        Seven smallest=loc;
        for (int g=0;g<24;++g) {
            Seven v=loc;
            for (int& s:v) s=renamed[s][g];
            sort(v.begin(),v.end());
            smallest=min(smallest,v);
        }
        if (!tested.insert(smallest).second) return;
        Seven unique{};
        for (int t=0;t<cells;++t) {
            int mask=0;
            for (int j=0;j<7;++j) if (preimage[loc[j]][0][t]>=0) mask|=1<<j;
            if (!mask) return;
            supporters[t]=mask;
            if ((mask&(mask-1))==0) ++unique[first_index(mask)];
        }
        ++eligible;
        iota(order.begin(),order.end(),0);
        sort(order.begin(),order.end(),[&](int i,int j) {
            return unique[i]!=unique[j] ? unique[i]>unique[j] : i<j;
        });
        choose_permutations(0,0,State{});
    }
    void extras(int i,int start) {
        if (i==7) {test_shifts();return;}
        for (int s=start;s<int(shifts.size());++s) {
            loc[i]=s;
            extras(i+1,s);
        }
    }
    void verify(int expected,int coverable) {
        extras(4,0);
        cout<<"d="<<d<<" shift types="<<tested.size()<<" coverable="<<eligible<<" nodes";
        for (auto v:steps) cout<<" "<<v;
        cout<<" survivors="<<survivors<<endl;
        require(int(tested.size())==expected && eligible==coverable && !survivors);
    }
};
}
int main() {
    Enumeration(3).verify(92,92);
    Enumeration(4).verify(407,388);
    Enumeration(5).verify(1450,3);
    Enumeration(6).verify(4639,0);
    cout<<"PASS"<<endl;
}
