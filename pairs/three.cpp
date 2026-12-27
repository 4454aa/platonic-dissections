// C++17.  Finite check for three.md.
// The permutation, cycle and Boolean routines adapt ../tetra5/vertices.cpp.
// Input convention for p_i is (sigma_i x)_j = x[p_i[j]].
// All orderings are output-to-input, (P_j x)_i = x[p_j(i)].
#include <algorithm>
#include <array>
#include <cassert>
#include <iostream>
#include <numeric>
#include <vector>
using namespace std;
using V=array<int,4>;
using Four=array<V,4>;
using Arc=array<int,3>;
const V id{0,1,2,3};
vector<V> S;
int exceptions;
int index_of(V p) {
    auto it=find(S.begin(),S.end(),p);
    assert(it!=S.end()); return int(it-S.begin());
}
V compose(V p,V q) {
    V r{};
    for (int i:id) r[i]=p[q[i]];
    return r;
}
V inv(V p) {
    V r{};
    for (int i:id) r[p[i]]=i;
    return r;
}
int num_labels(const Four& p) {
    V used{};
    for (int i:id) used[p[i][i]]=1;
    return accumulate(used.begin(),used.end(),0);
}
bool canonical(const Four& p) {
    // Permute target coordinates preserving the exceptional set.
    // Renumber the source to restore p_0 = id.
    for (V h:S) if (all_of(h.begin(),h.begin()+exceptions,[](int y){return y<exceptions;})) {
        Four r{};
        for (int i:id) r[i]=compose(inv(compose(p[h[0]],h)),compose(p[h[i]],h));
        if (r<p) return false;
    }
    return true;
}
bool cycle_filter(const Four& p) {
    // Arc (a,b,w) means X_a >= X_b + w.
    vector<Arc> edges;
    Four W{};
    for (int i:id) for (int j:id) if(j!=i) ++W[i][p[j][i]];
    for (V d:S) {
        V t=inv(d);
        int a=index_of(compose(d,inv(p[t[0]])));
        int b=index_of(compose(d,inv(p[t[1]])));
        int f=t[3];
        bool tainted=f<exceptions; for(int l=exceptions;l<4;++l) if(W[f]==W[l]) tainted=false;
        if (tainted && t[2]<exceptions) continue;
        edges.push_back({a,b,tainted?0:1});
        edges.push_back({b,a,tainted?-2:-1});
    }
    int x[24]={};
    for (int iteration=1;iteration<=24;++iteration) {
        bool changed=false;
        for (auto [a,b,w]:edges) if (x[a]<x[b]+w) {
            x[a]=x[b]+w;
            changed=true;
        }
        if (!changed) return true;
    }
    return false; // positive cycle, since every simple path has <=23 arcs
}
struct Row {
    V vars{};
    int n=0;
    bool exact=false;
};
struct System {
    vector<Row> rows;
    vector<vector<int>> incident;
    vector<int> state,trail;
    void add(Row c) {
        for (int i=0;i<c.n;++i) {
            int x=c.vars[i];
            if (int(incident.size())<=x) incident.resize(x+1);
            incident[x].push_back(int(rows.size()));
        }
        rows.push_back(c);
    }
    bool set_var(int x,int v) {
        if (state[x]>=0) return state[x]==v;
        state[x]=v;trail.push_back(x);return true;
    }
    bool force(int j) {
        const Row& c=rows[j];
        int ones=0,unset=0,last=-1;
        for (int i=0;i<c.n;++i) {
            int x=c.vars[i];
            if (state[x]==1) ++ones;
            if (state[x]<0) { ++unset; last=x; }
        }
        if (ones>1 || (c.exact && ones+unset==0)) return false;
        if (ones) {
            for (int i=0;i<c.n;++i) {
                int x=c.vars[i];
                if (state[x]<0 && !set_var(x,0)) return false;
            }
        } else if (c.exact && unset==1) return set_var(last,1);
        return true;
    }
    bool propagate(size_t from) {
        for (size_t i=from;i<trail.size();++i)
            for (int r:incident[trail[i]]) if (!force(r)) return false;
        return true;
    }
    void undo(size_t mark) {
        while (trail.size()>mark) { state[trail.back()]=-1; trail.pop_back(); }
    }
    bool solve() {
        state.assign(incident.size(),-1);
        for (int i=0;i<int(rows.size());++i) if (!force(i)) return false;
        if (!propagate(0)) return false;
        // A variable that fails a local test must take its other value.
        size_t before;
        do {
            before=trail.size();
            for (int y=0;y<int(state.size());++y) {
                if (state[y]>=0 || incident[y].empty()) continue;
                size_t mark=trail.size();
                for (int v:{1,0}) {
                    bool ok=set_var(y,v) && propagate(mark);
                    undo(mark);
                    if (!ok) {
                        if (!set_var(y,1-v) || !propagate(mark)) return false;
                        break;
                    }
                }
            }
        } while (trail.size()>before);
        return true; // undecided cases are kept
    }
};
vector<V> board(int n) {
    vector<V> a;
    for (int i=0;i<=n;++i)
    for (int j=0;j<=n-i;++j)
    for (int k=0;k<=n-i-j;++k)
        a.push_back({i,j,k,n-i-j-k});
    return a;
}
struct Test {
    struct Record {
        bool exact;
        array<array<int,24>,4> t;
    };
    vector<Record> records;
    vector<pair<int,int>> apex;
    Test(int n,int r) {
        const auto src=board(n-1);
        for(int i:id) {
            V x{}; x[i]=n-1;
            int u=int(lower_bound(src.begin(),src.end(),x)-src.begin());
            for (int a=0;a<24;++a) if(S[a][i]==3) apex.push_back({24*u+a,i});
        }
        for (V y:board(n)) if (n-*max_element(y.begin(),y.end())<=r) {
            for (V d:S) {
                Record z{};
                for (int j:id) {
                    if (j>=exceptions && y[j]==0 && d[j]<exceptions) z.exact=true;
                    for (int a=0;a<24;++a) {
                        int& key=z.t[j][a]; key=-1;
                        if (y[j]==0) continue;
                        V x{},e{};
                        for (int i:id) {
                            x[S[a][i]]=y[i]-(i==j);
                            e[S[a][i]]=d[i];
                        }
                        auto it=lower_bound(src.begin(),src.end(),x);
                        assert(it!=src.end() && *it==x);
                        key=int(it-src.begin())*24+index_of(e);
                    }
                }
                records.push_back(z);
            }
        }
    }
    bool possible(const Four& p, int absent) const {
        System s;
        V ids{},labs{};
        for (int i:id) {
            ids[i]=index_of(p[i]);
            labs[p[i][i]]=1;
        }
        for(auto [v,i]:apex) if(labs[i] || i==absent) {
            // Duplicating an entry in an at-most-one row forces zero.
            Row c; c.exact=labs[i]; c.n=c.exact?1:2;
            c.vars[0]=c.vars[1]=v;
            s.add(c);
        }
        for (const auto& z:records) {
            Row c; c.exact=z.exact;
            for (int j:id) {
                int x=z.t[j][ids[j]];
                if (x>=0) c.vars[c.n++]=x;
            }
            s.add(c);
        }
        return s.solve();
    }
};
// Classify a surviving case by the applicable geometric contradiction.
int reason(const Four& p, int absent) {
    V labels{};
    vector<V> moves;
    for (int i:id) labels[i]=p[i][i];
    for (int i:id) for (int j:id) if(i<j && labels[i]==labels[j])
        moves.push_back(compose(inv(p[j]),p[i]));
    assert(moves.size()==2);
    V a=moves[0],b=moves[1];
    auto fixed_point_free=[](V s) {
        for (int i:id) if(s[i]==i) return false;
        return true;
    };
    if(a==b && compose(a,a)==id && fixed_point_free(a)) return 1;
    if((a==b || a==inv(b)) && compose(a,a)!=id
        && fixed_point_free(a)) return 2;
    if(exceptions!=2) return 0;
    if(labels[0]!=labels[1] && fixed_point_free(a) && fixed_point_free(b))
        return 3;

    // Count distinct points lambda e_i + e_j forced into D, with
    // i or j exceptional.  Matching slot (k,l) has a non-absent corner.
    int points=0;
    for(int i:id) for(int j:id)
        if(i!=j && (i<2 || j<2) && p[j][i]==absent) {
            bool force=false;
            for(int k:id) for(int l:id)
                if(k!=l && labels[i]==labels[k] && p[i][j]==p[k][l]
                    && p[l][k]!=absent) force=true;
            points+=force;
        }
    if(points>1) return 4;
    return 0;
}
int main() {
    V h=id;
    do { S.push_back(h); } while(next_permutation(h.begin(),h.end()));
    bool ok=true;
    for(exceptions=1;exceptions<=2;++exceptions) {
        int total=0,unique=0,cycles=0;
        int counts[5]={};
        vector<Test> tests;
        for(int n=2;n<=10;n++) tests.emplace_back(n,min(4,n));
        for(V a:S) for(V b:S) for(V c:S) {
            Four p{id,a,b,c};
            V used{};
            for(int j:id) ++used[p[j][j]];
            if(num_labels(p)!=2 || used[0]!=2) continue;
            ++total;
            if(!canonical(p)) continue;
            ++unique;
            if(!cycle_filter(p)) continue;
            ++cycles;
            for(int absent:id) if(!used[absent]) {
                bool survives=false;
                for(const Test& t:tests) if(t.possible(p,absent)) {
                    survives=true;
                    break;
                }
                if(!survives) continue;
                int r=reason(p,absent);
                ++counts[r];
                if(r==0) {
                    ok=false;
                    cout<<"unclassified: ";
                    for (V v:p) { for(int i:v) cout<<i; cout<<" "; }
                    cout<<"missing="<<absent<<endl;
                }
            }
        }
        cout<<"exceptions="<<exceptions<<" total="<<total
            <<" canonical="<<unique<<" cycles="<<cycles<<" cases="<<2*cycles;
        for(int r=1;r<=4;++r) cout<<" type"<<r<<"="<<counts[r];
        cout<<" remaining="<<counts[0]<<endl;
    }
    cout<<(ok?"PASS":"UNRESOLVED")<<endl;
    return ok?0:1;
}
