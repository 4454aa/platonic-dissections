// C++17. The finite part of the vertex-preimage theorem in vertices.md.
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
const Four type0{id,V{0,2,1,3},V{1,0,2,3},V{3,2,0,1}};
const Four type1{id,V{0,2,1,3},V{1,0,2,3},V{0,2,3,1}};
const Four type2{id,V{0,2,1,3},V{1,2,0,3},V{2,3,0,1}};
const Four type3{id,V{1,2,3,0},V{0,1,3,2},V{2,1,0,3}};
vector<V> S;
bool two;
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
    for (V h:S) if (two ? h[0]<2 && h[1]<2 : h[0]==0) {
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
        bool tainted=two ? f<2 && W[f]!=W[2] && W[f]!=W[3] : f==0;
        if (two && tainted && (d[0]==2 || d[1]==2)) continue;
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
    int require[2]={-1,-1};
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
                    if (j>=(two?2:1) && y[j]==0 && d[j]<2) z.exact=true;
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
                if(y==V{0,1,2,n-3} && d==id) require[0]=int(records.size());
                if(y==V{0,2,n-3,1} && d==V{0,2,3,1}) require[1]=int(records.size());
                records.push_back(z);
            }
        }
    }
    bool possible(const Four& p,int extra=-1) const {
        System s;
        V ids{};
        for (int i:id) ids[i]=index_of(p[i]);
        V labs{};
        for(int i:id) labs[p[i][i]]=1;
        // In the two-exception case force membership at complete corners
        // and force absence at the omitted one (a duplicated at-most-one).
        if(two) for(auto [v,i]:apex) {
            Row c; c.exact=labs[i];c.n=c.exact?1:2;
            c.vars[0]=c.vars[1]=v;s.add(c);
        }
        if(extra>=0) assert(require[extra]>=0);
        int nr=0;
        for (const auto& z:records) {
            Row c;
            c.exact=z.exact || (extra>=0 && nr==require[extra]); ++nr;
            for (int j:id) {
                int x=z.t[j][ids[j]];
                if (x>=0) c.vars[c.n++]=x;
            }
            s.add(c);
        }
        return s.solve();
    }
};
void print(const Four& p) {
    for (V v:p) {
        for (int a:v) cout<<a;
        cout<<" ";
    }
}
vector<Four> reduce(const vector<Four>& v,int n,int r) {
    Test b(n,r);
    vector<Four> out;
    for (const Four& p:v) if (b.possible(p)) out.push_back(p);
    cout<<"n="<<n<<" radius="<<r<<" : "<<v.size()<<" -> "<<out.size()<<endl;
    return out;
}
bool run() {
    cout<<"exceptional="<<(two?2:1)<<endl;
    int labels=0,unique=0;
    vector<Four> start;
    for (V a:S) for (V b:S) for (V c:S) {
        Four p{id,a,b,c};
        if (num_labels(p)<3) continue;
        ++labels;
        if (!canonical(p)) continue;
        ++unique;
        if (cycle_filter(p)) start.push_back(p);
    }
    cout<<"labels="<<labels<<" canonical="<<unique<<" cycle="<<start.size()<<endl;
    bool ok=true;
    auto inspect=[&](vector<Four> cases,int n){
        for(auto& p:cases){
            if(n<7 || (p!=type0 && (!two || (p!=type1 && p!=type2 && p!=type3)))) {ok=false;print(p);cout<<endl;}
            if(p==type3){
                Test t(n,3);
                for(int i=0;i<2;++i) if(t.possible(type3,i)){
                    cout<<"need more for radius 3 n="<<n<<" point "<<i<<endl;
                    ok=false;
                }
            }
        }
    };
    for(int n=2;n<=7;++n) inspect(reduce(start,n,n),n);
    auto middle=reduce(start,8,3);
    for (int n=8;n<=11;++n) inspect(reduce(middle,n,n),n);
    inspect(reduce(middle,12,5),12);
    return ok;
}
int main() {
    V h=id;
    do { S.push_back(h); } while (next_permutation(h.begin(),h.end()));
    bool ok=true;
    for(bool b:{false,true}) { two=b; if(!run()) ok=false; }
    cout<<(ok?"PASS":"UNRESOLVED")<<endl;
    return ok?0:1;
}
